"""Experimental Q-Chem TDA sum-over-states Herzberg-Teller operators."""
import re
import numpy as np
from . import parser
from .fc_input import HA, CM, sp_rotation
from .vibronic import BOHR, SCALE


def _rows(text, header):
    """Read the numeric rows of one STS_MOM table."""
    section = text.partition(header)[2]
    started = False
    for line in section.splitlines()[1:]:
        fields = line.split()
        if fields and fields[0].isdigit():
            started = True
            yield fields
        elif started or (fields and not line.startswith(" ")):
            break


def _dipoles(text, data, spin, *, reference=True):
    ids = [idx for idx, label in zip(data["indices"], data["spins"]) if label == spin]
    singlet = spin == "Singlet"
    if singlet:
        ids.insert(0, 0)
    if len(ids) <= int(singlet):
        raise ValueError(f"No {spin} roots in TDA job")
    mu = np.full((len(ids), len(ids), 3), np.nan)
    if singlet:
        mu[0, 1:] = mu[1:, 0] = data["tdm_singlets"]
    if reference:
        for label in ([spin+" Excited", "Ground"] if singlet else [spin+" Excited"]):
            for row in _rows(text, "Electron Dipole Moments of "+label+" State"):
                i = ids.index(int(row[0]))
                mu[i, i] = row[1:4]
    for label in ([spin, "Ground and "+spin] if singlet else [spin]):
        for row in _rows(text, "Transition Moments Between "+label+" Excited States"):
            i, j = (ids.index(int(v)) for v in row[:2])
            mu[i, j] = mu[j, i] = row[2:5]
    if reference and not np.isfinite(mu).all():
        raise ValueError(f"Incomplete {spin} STS_MOM tables")
    return mu


def _phases(mu, other):
    """Find relative real root signs from redundant signed dipole products."""
    signs = np.zeros(len(mu))
    signs[0] = 1
    edges = []
    for i, j in zip(*np.triu_indices(len(mu), 1)):
        a, b = mu[i, j], other[i, j]
        if not np.isfinite(b).all():
            continue
        sign = 1 if a @ b >= 0 else -1
        size = np.linalg.norm(a)
        if np.linalg.norm(a-sign*b) > 2e-4 + .01*size:
            raise ValueError(f"Different transition moments for roots {i}, {j}")
        if size > 1e-3:
            edges.append((i, j, sign))
    for _ in range(len(mu)):
        for i, j, sign in edges:
            if signs[i] and signs[j] and signs[i]*signs[j] != sign:
                raise ValueError("Inconsistent transition moment phases")
            if signs[i]:
                signs[j] = sign*signs[i]
            elif signs[j]:
                signs[i] = sign*signs[j]
    if not signs.all():
        raise ValueError("Cannot align root phases. Need signed STS_MOM or overlaps")
    return signs


def _nacs(block, minimum, spin, energies, mu, rotation):
    data = parser.parse_block(block)
    roots = data[spin.lower()+"s"]
    if (set(data["spins"]) != {spin} or len(roots) != len(energies)
            or not np.allclose(roots, energies, atol=.0005, rtol=0)
            or np.any(np.diff(roots) <= .001)):
        raise ValueError(f"Unmatched or unresolved {spin} NAC roots")
    r = sp_rotation(block, minimum)
    other = _dipoles(block, data, spin, reference=False)
    signs = _phases(mu, other @ r @ rotation.T)
    e = np.r_[0., roots] if spin == "Singlet" else roots
    d = np.zeros((len(e), len(e), len(minimum.energy)))
    seen = set()
    parts = re.split(r"between states\s+(\d+)\s+and\s+(\d+)", block, flags=re.I)
    for left, right, section in zip(parts[1::3], parts[2::3], parts[3::3]):
        i, j = int(left)-int(spin == "Triplet"), int(right)-int(spin == "Triplet")
        pair = tuple(sorted((i, j)))
        if not 0 <= pair[0] < pair[1] < len(e) or pair in seen:
            raise ValueError(f"Unexpected {spin} NAC pair {left}/{right}")
        seen.add(pair)
        gap = re.search(r"Ej-Ei\s*=\s*([-+.0-9Ee]+)", section)
        if gap and abs(float(gap[1])*HA - (e[j]-e[i])) > .0005:
            raise ValueError(f"Wrong ETF energy gap for {spin} {left}/{right}")
        rows = []
        for line in section.partition("with ETF")[2].splitlines():
            fields = line.split()
            if len(fields) == 4 and fields[0] == str(len(rows)+1):
                rows.append([float(x.replace("D", "E")) for x in fields[1:]])
            elif rows:
                break
        if len(rows) != len(minimum.mass) or not np.isfinite(rows).all():
            raise ValueError(f"Incomplete {spin} ETF vector {left}/{right}")
        vector = (np.array(rows) @ r / np.sqrt(minimum.mass[:, None])).ravel()
        d[i, j] = signs[i]*signs[j]*(vector @ minimum.modes)/(BOHR*1e10)
        d[j, i] = -d[i, j]
    if len(seen) != len(e)*(len(e)-1)//2:
        raise ValueError(f"Missing {spin} ETF pairs")
    return d


def _soc(text, ns, nt):
    convention = parser._soc_convention(text)
    h = np.full((ns, nt, 3), np.nan, complex)
    pattern = (r"SOC between the (singlet ground|S\d+) state and excited triplet "
               r"states \(ms=(-?\d)\):\s*\n((?:\s*T\d+\(ms=[^\n]+\n)+)")
    for state, ms, rows in re.findall(pattern, text):
        i = 0 if state == "singlet ground" else int(state[1:])
        for row in rows.strip().splitlines():
            label, real, sign, imag, unit = row.split()
            j = int(label[1:].split("(")[0])-1
            # Older versions repeat ms=1 on the S0/ms=-1 rows. Use the
            # block header and verify the time-reversal relation below.
            legacy = i == 0 and ms == "-1" and label.endswith("(ms=1)")
            if unit != "cm-1" or not (legacy or label.endswith(f"(ms={ms})")):
                raise ValueError("Unexpected SOC components")
            raw = parser._soc_number(real, sign, imag)
            h[i, j, int(ms)] = parser._align_soc(raw, convention, int(ms), i == 0)*CM
    if not np.isfinite(h).all():
        raise ValueError("Missing signed SOC components")
    if not np.allclose(h[:, :, 1], -h[:, :, -1].conj(), atol=2e-6*CM):
        raise ValueError("Inconsistent SOC spin components")
    return h


def _gradient(v, left, right):
    """<di|V|j> + <i|V|dj>, d[m,i,k] = <m|partial_k i>."""
    return (np.einsum("mik,mja->ijak", left, v)
            + np.einsum("ima,mjk->ijak", v, right))


def _phosph(es, et, s, t, h, ds, dt, dh):
    """Spin-summed dipole components before squaring, fixed denominators."""
    gap = et[0]-np.r_[0., es]
    if np.min(abs(gap)) < .001 or np.min(et) < .001:
        raise ValueError("Near-degenerate phosphorescence denominators")
    value = np.zeros((3, 3), complex)
    grad = np.zeros((3, 3, ds.shape[-1]), complex)
    for mu, gmu, soc, gsoc, denom in (
            (s[0], ds[0], h[:, 0], dh[:, 0], gap),
            (t[:, 0], dt[:, 0], h[0], dh[0], -et)):
        value += mu.T @ (soc/denom[:, None])
        grad += np.einsum("iak,ib->abk", gmu, soc/denom[:, None])
        grad += np.einsum("ia,ibk->abk", mu/denom[:, None], gsoc)
    return value.ravel(), grad.reshape(9, -1)


def read(text, minimum, state, targets):
    """Return local operators in atomic dipole units or eV per sqrt(amu) Å."""
    blocks = text.split("Have a nice day")[:-1]
    triplet = state == "T1"
    if len(blocks) < 3 + int(triplet):
        raise ValueError(f"{state} HT needs completed vacuum, PCM and same-spin NAC jobs")
    first = blocks[0]
    for block in [first, *blocks[2:3+int(triplet)]]:
        if "TDDFT/TDA Excitation Energies" not in block or re.search(
                r"^\s*solvent_method\s*=?\s*pcm", block, re.M | re.I):
            raise ValueError("HT requires vacuum TDA for SOC, moments and NACs")
    data = parser.parse_block(first)
    r = sp_rotation(first, minimum)
    es, et = data["singlets"], data["triplets"]
    s = _dipoles(first, data, "Singlet")
    de = _nacs(blocks[2], minimum, "Singlet", es, s, r)
    ds = _gradient(s, de, de)
    if not triplet:
        return {"mu": (s[0, 1], ds[0, 1])}
    t = _dipoles(first, data, "Triplet")
    du = _nacs(blocks[3], minimum, "Triplet", et, t, r)
    h = _soc(first, len(s), len(t))
    dh = _gradient(h, de, du)
    ops = {"isc": (h[1, 0], dh[1, 0]), "ground": (h[0, 0], dh[0, 0])}
    if "S0" in targets:
        ops["mu"] = _phosph(es, et, s, t, h, ds, _gradient(t, du, du), dh)
    return ops


def operators(local, i, f, j, k, energy):
    """Use one T1 expansion in both directions of S1/T1 transfer."""
    ops = {}
    if "T1" not in (i, f) or f == "S0":
        ops["ht_mu"] = local[i]["mu"]
    if i == "T1" and f == "S0":
        ops["ht_soc"] = local[i]["ground"]
    if {i, f} == {"S1", "T1"}:
        c, g = local["T1"]["isc"]
        ops["ht_soc"] = (c, g) if i == "T1" else ((c+g@k).conj(), (g@j).conj())
    return {key: (c, g/(SCALE*np.sqrt(energy))) for key, (c, g) in ops.items()}

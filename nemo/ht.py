"""Experimental Q-Chem TDA sum-over-states Herzberg-Teller operators."""
import re
import warnings
import numpy as np
from . import parser
from .fc_input import HA, sp_rotation
from .soc import CM, _dipoles, _soc, dipole_matrix, mixing_energies, solve
from .vibronic import BOHR, SCALE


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


def _mixed_phosph(es, et, s, t, h, ds, dt, dh):
    """T1 dipole and parallel-transport derivative at fixed spin-free energies.

    Differentiate the ground state and the three-dimensional T1 subspace,
    never individual rotations inside that manifold. The NAC approximation
    to the electronic operators is the same as for perturbative HT.
    """
    levels, u = solve(es, et, h)
    ns, n = len(s), len(u)
    target = np.arange(ns, ns+3)
    basis = np.r_[0, target]
    mu = dipole_matrix(s, t)
    mixed = np.einsum("ia,ijx,jb->abx", u.conj(), mu, u, optimize=True)

    # Matrix elements of dH between all eigenstates and four selected columns.
    def rotate(left, tensor, right):
        return np.einsum("ia,ijq,jb->abq", left.conj(), tensor, right, optimize=True)

    block = dh.reshape(ns, n-ns, -1)
    response = (rotate(u[:ns], block, u[ns:, basis])
                + rotate(u[ns:], block.conj().swapaxes(0, 1), u[:ns, basis]))
    gaps = levels[basis][None, :] - levels[:, None]
    external = np.ones_like(gaps, dtype=bool)
    external[0, 0] = False
    external[target, 1:] = False
    # In a remaining exact degeneracy the individual parent derivative is
    # undefined. Use parallel transport of the entire degenerate space.
    degenerate = abs(gaps) <= 64*np.finfo(float).eps*max(abs(levels))
    if np.any(external & degenerate):
        warnings.warn("Degenerate SOC subspaces: HT omits rotations within the exact degeneracy")
    active = external & ~degenerate
    response[~active] = 0
    response[active] /= gaps[active, None]

    # <dg|mu|T> + <g|mu|dT> + <g|dmu|T>. Keep m fixed in the triplet dipoles.
    grad = np.einsum("iq,ibx->xbq", response[:, 0].conj(), mixed[:, target])
    grad += np.einsum("ix,ibq->xbq", mixed[0], response[:, 1:])
    for rows, tensor in [(slice(ns), ds)] + [(slice(ns+m, n, 3), dt) for m in range(3)]:
        grad += np.einsum("i,ijxq,jb->xbq", u[rows, 0].conj(), tensor,
                          u[rows][:, target], optimize=True)
    return mixed[0, target].T.ravel(), grad.reshape(9, -1)


def read(text, minimum, state, targets, *, diagonalize_soc=False, retained=None):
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
        dt = _gradient(t, du, du)
        if diagonalize_soc:
            if parser._soc_convention(first) is None:
                raise ValueError("SOC diagonalization requires a validated TDA SOC convention")
            # Match the Condon state space after vacuum/PCM truncation. The
            # electronic gradients above still use all available NAC roots.
            n, m = retained if retained is not None else (len(es), len(et))
            es, et = mixing_energies(first, data, es[:n], et[:m])
            ns = n+1
            ops["mu"] = _mixed_phosph(es, et, s[:ns, :ns], t[:m, :m], h[:ns, :m],
                                      ds[:ns, :ns], dt[:m, :m], dh[:ns, :m])
        else:
            ops["mu"] = _phosph(es, et, s, t, h, ds, dt, dh)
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

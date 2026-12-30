"""Spin-mixed radiative moments in the retained Q-Chem TDA space."""
from pathlib import Path
import re

import numpy as np
from scipy.constants import c, h, electron_volt, physical_constants
from scipy.optimize import linear_sum_assignment

from . import parser

CM = h*c*100/electron_volt
HA = physical_constants["Hartree energy in eV"][0]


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


def triplet_soc(text, nt):
    """Signed <Ti,m|Hso|Tj,n> in eV. Order each root as 0,+1,-1.

    Q-Chem prints only i<j and the six nonzero spin pairs. Checkpoint
    reconstructions fix the relative convention with respect to _soc.
    """
    convention = parser._soc_convention(text)
    if convention is None:
        raise ValueError("Triplet SOC requires a validated Q-Chem TDA CALC_SOC=TRUE convention")
    matrix = np.zeros((nt, 3, nt, 3), complex)
    seen = set()
    pattern = (r"SOC between the T(\d+) \(ms=(-?\d)\) state and excited triplet "
               r"states \(ms=(-?\d)\):\s*\n((?:\s*T\d+\(ms=[^\n]+\n)+)")
    for root, ma, mb, rows in re.findall(pattern, text):
        i, a, b = int(root)-1, int(ma), int(mb)
        for row in rows.strip().splitlines():
            label, real, sign, imag, unit = row.split()
            j = int(label[1:].split("(")[0])-1
            key = i, a, j, b
            if (not 0 <= i < j < nt or key in seen or unit != "cm-1"
                    or not label.endswith(f"(ms={mb})")):
                raise ValueError(f"Unexpected triplet SOC entry {key}")
            seen.add(key)
            raw = parser._soc_number(real, sign, imag)
            if convention == 6:
                value = -raw
            else:
                value = raw.conjugate()
                if {a, b} == {0, 1}:
                    value = -value
            matrix[i, a, j, b] = value*CM
            matrix[j, b, i, a] = value.conjugate()*CM
    expected = {(i, a, j, b) for i in range(nt) for j in range(i+1, nt)
                for a, b in ((0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (-1, -1))}
    if seen != expected:
        raise ValueError("Incomplete signed triplet-triplet SOC matrix")
    return matrix.reshape(3*nt, 3*nt)


def mixing_energies(text, data, singlets, triplets):
    """Recover sub-0.1 meV splittings when Q-Chem prints total energies.

    Use a complete matching set only. Leave Nemo's reference photon energies
    and solvent corrections untouched.
    """
    ground = re.search(r"^\s*Total energy(?: in the final basis set)?\s*=\s*([-0-9.]+)", text, re.M)
    rows = re.findall(r"Total energy for state\s+(\d+):\s*([-0-9.]+)\s+au", text)
    if ground and [int(i) for i, _ in rows] == list(data["indices"]):
        values = (np.array([float(v) for _, v in rows])-float(ground[1]))*HA
        spins = np.asarray(data["spins"])
        es = values[spins == "Singlet"][:len(singlets)]
        et = values[spins == "Triplet"][:len(triplets)]
        if (np.allclose(es, singlets, atol=6e-5, rtol=0)
                and np.allclose(et, triplets, atol=6e-5, rtol=0)):
            return es, et
    return singlets, triplets


def solve(es, et, coupling, tt):
    """Energies in eV, coupling[s,t,m] = <S_s|Hso|T_t,m>, including S0.

    Return columns in parent order. Triplet columns span a manifold, with
    no individual m assignment after mixing. tt is ordered by root then m.
    """
    ns, nt = len(es)+1, len(et)
    energy = np.r_[0., es, np.repeat(et, 3)]
    if (coupling.shape != (ns, nt, 3) or not nt or ns < 2
            or not np.isfinite(coupling).all() or not np.isfinite(energy).all()
            or np.any(energy[1:] <= 0)):
        raise ValueError("Invalid SOC dimensions, couplings or excitation energies")
    matrix = np.diag(energy.astype(complex))
    matrix[:ns, ns:] = coupling.reshape(ns, -1)
    matrix[ns:, :ns] = matrix[:ns, ns:].conj().T
    if (tt.shape != (3*nt, 3*nt) or not np.isfinite(tt).all()
            or not np.allclose(tt, tt.conj().T, atol=1e-14, rtol=0)):
        raise ValueError("Invalid triplet-triplet SOC matrix")
    matrix[ns:, ns:] += tt
    levels, u = np.linalg.eigh(matrix)
    # Maximize total parent weight globally, with three slots per triplet.
    # Pin the physical ground state. Never count the same eigenstate twice.
    weights = abs(u[1:, 1:])**2
    triplet = weights[ns-1:].reshape(nt, 3, -1).sum(axis=1)
    weights[ns-1:] = triplet.repeat(3, axis=0)
    _, order = linear_sum_assignment(weights, maximize=True)
    order = np.r_[0, order+1]
    return levels[order], u[:, order]


def dipole_matrix(s, t):
    """Electric dipoles in a.u., conserving spin projection, including diagonals."""
    ns = len(s)
    n = ns+3*len(t)
    mu = np.zeros((n, n, 3))
    mu[:ns, :ns] = s
    for m in range(3):
        mu[ns+m::3, ns+m::3] = t
    # Subtract a common origin before mixing large permanent moments.
    i = np.arange(n)
    mu[i, i] -= s[0, 0]
    return mu


def diagnostics(filename):
    """Report parent-resolved mixing in the first TDA job, before solvation.

    Each row corresponds to one mixed state. Triplets have three rows,
    sorted within their assigned parent, not labeled by spin projection.
    No shift is applied to the spin-free gaps in the ISC rate expression.
    """
    import pandas as pd

    text = Path(filename).read_text(encoding="utf-8").split("Have a nice day", 1)[0]
    data = parser.parse_block(text)
    es, et = mixing_energies(text, data, data["singlets"], data["triplets"])
    ns, nt = len(es)+1, len(et)
    tt = triplet_soc(text, nt)
    levels, u = solve(es, et, _soc(text, ns, nt), tt)
    rows = []
    for i, energy in enumerate(np.r_[0., es, et]):
        first = i if i < ns else ns+3*(i-ns)
        block = slice(first, first+(1 if i < ns else 3))
        parent = f"S{i}" if i < ns else f"T{i-ns+1}"
        for j in np.argsort(levels[block])+first:
            gap = levels[j]-levels[0]
            rows.append((parent, energy, gap, gap-energy,
                         np.sum(abs(u[block, j])**2), np.sum(abs(u[:ns, j])**2)))
    return pd.DataFrame(rows, columns=["parent", "spin_free_eV", "mixed_eV", "shift_eV",
                                       "parent_weight", "singlet_weight"])


def isc_diagnostics(filename, singlet=1):
    """Compare spin-free and triplet-only dressed ISC channels at one geometry.

    The S-T operator remains off-diagonal. In each direction the same
    sublevel matrix elements enter the golden rule. No line shape,
    populations, solvent correction or thermal averaging is applied here.
    """
    import pandas as pd

    text = Path(filename).read_text(encoding="utf-8").split("Have a nice day", 1)[0]
    data = parser.parse_block(text)
    es, et = mixing_energies(text, data, data["singlets"], data["triplets"])
    ns, nt = len(es)+1, len(et)
    if not 0 <= singlet < ns:
        raise ValueError("Singlet index outside the TDA state space")
    tt = triplet_soc(text, nt)
    st = _soc(text, ns, nt)[singlet].ravel()
    levels, u = np.linalg.eigh(np.diag(np.repeat(et, 3))+tt)
    weight = (abs(u)**2).reshape(nt, 3, 3*nt).sum(axis=1)
    _, order = linear_sum_assignment(weight.repeat(3, axis=0), maximize=True)
    initial = np.r_[0., es][singlet]
    dressed = st @ u
    rows = []
    for i, energy in enumerate(et):
        for j in sorted(order[3*i:3*i+3]):
            rows.append((f"T{i+1}", initial-energy, initial-levels[j], weight[i, j],
                         np.sum(abs(st[3*i:3*i+3])**2), abs(dressed[j])**2))
    return pd.DataFrame(rows, columns=["parent", "gap_eV", "dressed_gap_eV", "parent_weight",
                                       "parent_soc2_eV2", "sublevel_soc2_eV2"])


def phosph_osc(file, n_state, singlets, triplets):
    """Spin-summed strengths at spin-free gaps for Nemo's photon energy rescaling."""
    text = (Path("Geometries") / file).read_text(encoding="utf-8").split("Have a nice day", 1)[0]
    if parser._soc_convention(text) is None:
        raise ValueError("SOC diagonalization requires a validated Q-Chem TDA CALC_SOC=TRUE convention")
    data = parser.parse_block(text)
    ns, nt = len(singlets)+1, len(triplets)
    s = _dipoles(text, data, "Singlet")[:ns, :ns]
    t = _dipoles(text, data, "Triplet")[:nt, :nt]
    hst = _soc(text, len(data["singlets"])+1, len(data["triplets"]))[:ns, :nt]
    es, et = mixing_energies(text, data, singlets, triplets)
    tt = triplet_soc(text, len(data["triplets"]))[:3*nt, :3*nt]
    _, u = solve(es, et, hst, tt)
    mu = dipole_matrix(s, t)
    amplitudes = np.einsum("i,ija,jk->ka", u[:, 0].conj(), mu, u[:, ns:], optimize=True)
    norm = (abs(amplitudes)**2).reshape(nt, 3, 3).sum(axis=(1, 2))
    return (2/(3*HA)*np.asarray(triplets)*norm)[None, :n_state]


def pack_medium(file, es, et):
    """Keep the signed electronic data needed for later solvent changes."""
    import base64
    import zlib
    text = (Path("Geometries") / file).read_text().split("Have a nice day", 1)[0]
    if not parser._soc_convention(text):
        return None
    d = parser.parse_block(text)
    ns, nt = len(es)+1, len(et)
    a, b = mixing_energies(text, d, es, et)
    arrays = [a, b, _dipoles(text, d, "Singlet")[:ns, :ns],
              _dipoles(text, d, "Triplet")[:nt, :nt],
              _soc(text, len(d["singlets"])+1, len(d["triplets"]))[:ns, :nt],
              triplet_soc(text, len(d["triplets"]))[:3*nt, :3*nt]]
    raw = np.concatenate([x.ravel() for x in arrays]).astype("<c16")
    return base64.b64encode(zlib.compress(raw.tobytes())).decode("ascii")


def medium(row, static, optical, source="s0"):
    """Vertical gaps in one slow solvent field frozen around the spin-free source."""
    import base64
    import zlib
    if not 0 <= optical <= static+1e-14 or static > 1:
        raise ValueError("Require 0 <= alpha_opt <= alpha_static <= 1")
    ns = 1+sum(bool(re.fullmatch(r'e_s\d+', k)) for k in row.index)
    nt = sum(bool(re.fullmatch(r'e_t\d+', k)) for k in row.index)
    shapes = [(ns-1,), (nt,), (ns, ns, 3), (nt, nt, 3), (ns, nt, 3), (3*nt, 3*nt)]
    ends = np.cumsum([np.prod(shape) for shape in shapes])
    raw = zlib.decompressobj().decompress(base64.b64decode(row.mix_v1), int(16*ends[-1]+1))
    es, et, s, t, st, tt = [v.reshape(shape) for v, shape in
                            zip(np.split(np.frombuffer(raw, "<c16"), ends[:-1]), shapes)]
    labels = [f"s{i}" for i in range(ns)]+[f"t{i+1}" for i in range(nt)]
    chi = np.array([0.]+[row["chi_"+k] for k in labels[1:]])
    gamma = np.array([row["gamma_"+k] for k in labels])
    mu = np.array([[row[f"dmu_{k}_{axis}"] for axis in "xyz"] for k in labels[1:]])
    norm = np.linalg.norm(mu, axis=1)
    valid = np.isfinite(norm) & (norm > 0)
    if np.any(~valid & (chi[1:] > 0)):
        raise ValueError("Solvent SOC requires permanent dipole changes for all polar roots")
    q = np.zeros((ns+nt, 3))
    q[1:][valid] = mu[valid]*(np.sqrt(chi[1:][valid])/norm[valid])[:, None]
    # Subtract the S0 energy in the same field. Common field self-energy cancels.
    shift = static*(gamma[0]-gamma)-optical*chi-2*(static-optical)*(q@q[labels.index(source)])
    gaps = np.r_[0., es.real, et.real]+shift
    return gaps[1:ns], gaps[ns:], s.real, t.real, st, tt, q, gamma


def optical_states(row, static, optical, source="s0"):
    """One row per parent. Sum triplet strengths and average solvent response."""
    es, et, s, t, st, tt, q, gamma = medium(row, static, optical, source)
    levels, u = solve(es, et, st, tt)
    ns = len(s)
    moments = np.einsum("i,ija,jk->ka", u[:, 0].conj(), dipole_matrix(s, t), u)
    gaps = levels-levels[0]
    f = 2/(3*HA)*gaps*np.sum(abs(moments)**2, axis=1)
    weights = abs(u.T)**2
    w = np.column_stack((weights[:, :ns], weights[:, ns:].reshape(len(u), -1, 3).sum(2)))
    # In a diagonal reaction-field model the field is linear in density,
    # whereas its relaxation energy is quadratic in the field.
    dq = (w-w[0])@q
    chi = np.sum(dq**2, axis=1)
    out = np.column_stack((gaps, f, chi, w@gamma))
    trip = out[ns:].reshape(-1, 3, 4)
    avg = trip.mean(1)
    avg[:, 1] *= 3
    return out[:ns], avg

"""Experimental Q-Chem TDA sum-over-states Herzberg-Teller operators."""
import re
import warnings
import numpy as np
from . import parser
from .fc_input import HA, sp_rotation
from .soc import CM, _dipoles, _soc, dipole_matrix, mixing_energies, solve, triplet_soc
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
    # A close pair of resolved spectator roots enters through the product
    # of gap and NAC. Keep the isolation check for the emitting root.
    if (set(data["spins"]) != {spin} or len(roots) != len(energies)
            or not np.allclose(roots, energies, atol=.0005, rtol=0)
            or np.any(np.diff(roots) <= 0)
            or (len(roots) > 1 and roots[1]-roots[0] <= .001)):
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


def _triplet_gradient(tt, du):
    """Rotate both root indices, preserving the 3x3 spin blocks."""
    n = len(du)
    blocks = tt.reshape(n, 3, n, 3).transpose(0, 2, 1, 3).reshape(n, n, 9)
    grad = _gradient(blocks, du, du).reshape(n, n, 3, 3, -1)
    return grad.transpose(0, 2, 1, 3, 4).reshape(3*n, 3*n, -1)


def _fixed_basis(energies, nac, count):
    """Return dH within the retained space and rotations to excluded roots.

    <i|dH|j> = (E_j-E_i)<i|dj>. Keep the vacuum numerator fixed when
    adding the solvent potential. No division by a spectator gap.
    """
    e = np.asarray(energies[:count])
    if len(e) != count or np.any(np.diff(e) <= 0):
        raise ValueError("Unresolved vacuum energies in HT response")
    external = nac.copy()
    external[:count, :count] = 0.
    return (e[None, :]-e[:, None])[..., None]*nac[:count, :count], external


def _mixed_phosph(es, et, s, t, h, ds, dt, dh, tt, dtt, *, singlet=False, fixed=None):
    """S1 or T1 dipole and parallel-transport derivative at fixed spin-free energies.

    Differentiate the ground and target subspaces in a fixed basis.
    Rotations inside the T1 manifold are a choice of gauge.
    """
    levels, u = solve(es, et, h, tt)
    ns, n = len(s), len(u)
    target = np.array([1]) if singlet else np.arange(ns, ns+3)
    basis = np.r_[0, target]
    mu = dipole_matrix(s, t)
    mixed = np.einsum("ia,ijx,jb->abx", u.conj(), mu, u, optimize=True)

    # Matrix elements of dH between all eigenstates and four selected columns.
    def rotate(left, tensor, right):
        return np.einsum("ia,ijq,jb->abq", left.conj(), tensor, right, optimize=True)

    block = dh.reshape(ns, n-ns, -1)
    response = (rotate(u[:ns], block, u[ns:, basis])
                + rotate(u[ns:], block.conj().swapaxes(0, 1), u[:ns, basis])
                + rotate(u[ns:], dtt, u[ns:, basis]))
    if fixed is not None:
        hs, ht = fixed
        response += rotate(u[:ns], hs, u[:ns, basis])
        for m in range(3):
            rows = slice(ns+m, n, 3)
            response += rotate(u[rows], ht, u[rows, basis])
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
    return mixed[0, target].T.ravel(), grad.reshape(3*len(target), -1)


def read(text, minimum, state, targets, *, retained=None, medium_gaps=None):
    """Return local operators in atomic dipole units or eV per sqrt(amu) Å."""
    blocks = text.split("Have a nice day")[:-1]
    triplet = state == "T1"
    if len(blocks) < 3 + int(triplet or medium_gaps is not None):
        raise ValueError(f"{state} HT needs completed vacuum, PCM and same-spin NAC jobs")
    first = blocks[0]
    for block in [first, *blocks[2:3+int(triplet or medium_gaps is not None)]]:
        if "TDDFT/TDA Excitation Energies" not in block or re.search(
                r"^\s*solvent_method\s*=?\s*pcm", block, re.M | re.I):
            raise ValueError("HT requires vacuum TDA for SOC, moments and NACs")
    data = parser.parse_block(first)
    r = sp_rotation(first, minimum)
    es, et = data["singlets"], data["triplets"]
    s = _dipoles(first, data, "Singlet")
    de = _nacs(blocks[2], minimum, "Singlet", es, s, r)
    if not triplet and medium_gaps is None:
        ds = _gradient(s, de, de)
        return {"mu": (s[0, 1], ds[0, 1])}
    t = _dipoles(first, data, "Triplet")
    du = _nacs(blocks[3], minimum, "Triplet", et, t, r)
    h = _soc(first, len(s), len(t))
    dh = _gradient(h, de, du)
    ops = {"isc": (h[1, 0], dh[1, 0]), "ground": (h[0, 0], dh[0, 0])}
    if "S0" in targets:
        tt = triplet_soc(first, len(t))
        n, m = retained if retained is not None else (len(es), len(et))
        for roots, count in ((es, n), (et, m)):
            if count < len(roots) and roots[count]-roots[count-1] <= .001:
                raise ValueError("HT truncation splits a near-degenerate pair")
        es, et = mixing_energies(first, data, es[:n], et[:m])
        # Rotations within the model space are generated by dH below.
        # Only excluded states contribute explicit operator derivatives.
        hs, ext_s = _fixed_basis(np.r_[0., es], de, n+1)
        ht, ext_t = _fixed_basis(et, du, m)
        ds = _gradient(s, ext_s, ext_s)
        dt = _gradient(t, ext_t, ext_t)
        dh = _gradient(h, ext_s, ext_t)
        dtt = _triplet_gradient(tt, ext_t)
        if medium_gaps is not None:
            es, et = medium_gaps
        ns = n+1
        ops["mu"] = _mixed_phosph(es, et, s[:ns, :ns], t[:m, :m], h[:ns, :m],
                                  ds[:ns, :ns], dt[:m, :m], dh[:ns, :m],
                                  tt[:3*m, :3*m], dtt[:3*m, :3*m], singlet=not triplet,
                                  fixed=(hs, ht))
    return ops if triplet else {"mu": ops["mu"]}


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

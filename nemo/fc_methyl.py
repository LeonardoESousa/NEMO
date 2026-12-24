"""Independent threefold methyl rotors plus the constrained harmonic bath."""
from dataclasses import dataclass, replace
import numpy as np
from scipy.linalg import null_space
from threadpoolctl import threadpool_limits

from . import fc_fit, fc_rotors, tools
from .vibronic import HB, SCALE


@dataclass
class Partition:
    bonds: list
    inertia: np.ndarray
    stiffness: np.ndarray
    tangent: np.ndarray
    bath: np.ndarray
    internal: np.ndarray
    values: np.ndarray
    difference: object
    groups: np.ndarray


@threadpool_limits.wrap(limits=1, user_api="blas")
def partition(m):
    """Remove only methyl angles. Keep every other displacement harmonic."""
    bonds, _, a = fc_rotors.axes(m, methyl_only=True)
    if not bonds:
        return m, None
    h = (SCALE*m.energy)**2
    tangent = np.linalg.pinv(a)
    inertia = np.sum(tangent**2, axis=0)
    stiffness = 1/np.sum(a**2/h, axis=1)
    u = null_space(a)
    eigen, modes = np.linalg.eigh((u.T*h) @ u)
    bath = u @ modes
    values, diff, centers = fc_fit._coordinates(tools.adjacency(m.xyz, m.atoms), with_axes=True)
    q, w = fc_fit._internal(m, values, diff)
    groups = np.zeros((len(q), len(bonds)), bool)
    groups[-len(centers):] = (centers[:, None] == bonds).all(axis=2)
    internal = w[~groups.any(axis=1)] @ bath
    if np.linalg.matrix_rank(internal) != len(eigen):
        raise ValueError("Incomplete methyl bath coordinates")
    reduced = replace(m, energy=np.sqrt(eigen)/SCALE, modes=m.modes @ bath)
    return reduced, Partition(bonds, inertia, stiffness, tangent, bath, internal, q, diff, groups)


@threadpool_limits.wrap(limits=1, user_api="blas")
def transform(a, b, x, y, la, lb):
    if (x.bonds != y.bonds or not np.array_equal(x.groups, y.groups) or
            a.atoms != b.atoms or not np.allclose(a.mass, b.mass, atol=.005) or
            not np.array_equal(tools.adjacency(a.xyz, a.atoms), tools.adjacency(b.xyz, b.atoms))):
        raise ValueError("Methyl rotor assignments or connectivity differ between minima")
    z = np.exp(3j*(x.values-y.values)) @ x.groups
    if np.any(abs(z) < 1e-8):
        raise ValueError("Ambiguous methyl displacement")
    angle = np.angle(z)/3
    budget = (1-np.cos(3*angle))/9
    da, db = la-x.stiffness @ budget, lb-y.stiffness @ budget
    if min(da, db) < 0:
        raise ValueError("Methyl relaxation exceeds SP energy. Check roots and conformers")
    dq = x.difference(x.values, y.values)[~x.groups.any(axis=1)]
    j, cost = fc_fit.rotation(a.energy, b.energy, np.linalg.pinv(y.internal) @ x.internal)
    k = fc_fit.displacement(a.energy, b.energy, j, np.linalg.pinv(x.internal) @ dq,
                            np.linalg.pinv(y.internal) @ dq, da, db)
    return j, k, cost, angle


def _moments(ix, iy, kx, ky, shift, kbt, times, reverse_anchor, ic):
    """Exact finite-grid rotor sums. Include all three symmetry sectors."""
    theta, kin, p = fc_rotors.grid(max(ix, iy), 1, 1.35)
    ex, vx = np.linalg.eigh(kin/ix+np.diag(kx*(1-np.cos(3*theta))/9))
    ey, vy = np.linalg.eigh(kin/iy+np.diag(ky*(1-np.cos(3*(theta+shift)))/9))
    pop = np.exp(-(ex-ex[0])/kbt)
    pop /= pop.sum()
    keep = pop > 1e-16
    pop = pop[keep, None]
    vx = vx[:, keep]
    gap = ey-ex[keep, None]
    ov = vx.T @ vy
    coord = np.sin(3*(theta+shift if reverse_anchor else theta))/3
    mu = (vx.T*coord) @ vy
    terms = [ov**2, ov*mu, mu**2]
    if ic:
        derivative = np.fft.ifft(1j*p[:, None]*np.fft.fft(vx, axis=0), axis=0).real
        d = derivative.T @ vy
        terms.extend((ov*d, d**2))
    weights = np.array(terms)*pop
    excess = np.sum(weights[0]*gap)-ky*(1-np.cos(3*shift))/9
    weights = weights.reshape(len(terms), -1)
    keep = np.max(abs(weights), axis=0) > 1e-22
    # Block the exact Fourier sum to bound memory without energy binning.
    waves = np.empty((len(terms), len(times)), complex)
    phase = -1j*gap.ravel()[keep, None]/HB
    for start in range(0, len(times), 256):
        block = slice(start, start+256)
        waves[:, block] = weights[:, keep] @ np.exp(phase*times[block])
    return waves, excess


@threadpool_limits.wrap(limits=1, user_api="blas")
def merge(x, y, angles, kbt, times, reverse_anchor, gradients, first, traces):
    """Combine FC and operator moments, including all interference terms."""
    excess = 0.
    for index, shift in enumerate(angles):
        waves, delta = _moments(x.inertia[index], y.inertia[index], x.stiffness[index],
                                y.stiffness[index], shift, kbt, times, reverse_anchor, "ic" in traces)
        excess += delta
        norm = traces["corr"]
        for key, grad in gradients.items():
            bra, ket = first[key]
            v = grad[:, index]
            u, t = waves[3:5] if key == "ic" else waves[1:3]
            traces[key] = (traces[key]*waves[0] + (bra@v + ket@v.conj())*u
                           + np.vdot(v, v).real*norm*t)
            first[key] = (bra*waves[0][:, None]+(norm*u)[:, None]*v.conj(),
                          ket*waves[0][:, None]+(norm*u)[:, None]*v)
        traces["corr"] = norm*waves[0]
    return excess

"""Finite-temperature harmonic FC and first-derivative IC correlations.

Energy in eV, time in fs. Vibrational ground energies are accounted for in
E00, never in the oscillator occupation factors.
"""
import warnings
import numpy as np
from scipy.constants import hbar, atomic_mass, electron_volt, physical_constants
from threadpoolctl import threadpool_limits

HB = hbar / electron_volt * 1e15
BOHR = physical_constants["Bohr radius"][0]
SCALE = np.sqrt(atomic_mass * electron_volt) * 1e-10 / hbar


def rotation(x, y, mass):
    """Proper rotation between two mass-centred row-coordinate arrays."""
    u, _, vt = np.linalg.svd((mass[:, None] * x).T @ y)
    u[:, -1] *= np.linalg.det(u @ vt)
    return u @ vt


def centred(x, mass):
    return x - np.average(x, axis=0, weights=mass)


def transform(initial, final):
    """Return Qf = J Qi + K in sqrt(amu) Angstrom coordinates."""
    if initial.atoms != final.atoms or not np.allclose(initial.mass, final.mass, atol=.005):
        raise ValueError("Inconsistent atoms, order or isotope masses at the two minima")
    m = initial.mass
    x, y = centred(initial.xyz, m), centred(final.xyz, m)
    r = rotation(y, x, m)
    vf = (final.modes.T.reshape(-1, 3) @ r).reshape(len(final.energy), -1).T
    if initial.modes.shape != vf.shape:
        raise ValueError("Different vibrational dimensions")
    u, s, vt = np.linalg.svd(vf.T @ initial.modes)
    if min(s) < .75:
        raise ValueError("Poor vibrational subspace overlap. Check atom mapping and conformations")
    # Polar projection onto the common vibrational space. Use the same
    # displacement in reverse to preserve reciprocity.
    dx = ((x - y @ r) * np.sqrt(m[:, None])).ravel()
    return u @ vt, vf.T @ dx


def derivative_coefficients(initial, nac):
    """Cartesian d_ij in bohr^-1 to eV coefficients of d/dx_i (dimensionless x)."""
    projected = initial.modes.T @ (nac / np.sqrt(initial.mass[:, None])).ravel()
    return projected * hbar / BOHR * np.sqrt(initial.energy / (atomic_mass * electron_volt))


def _trace_log(matrix):
    """Continuous log determinant for I-(ZB)^2 via block Schur complements.

    ZB is contractive, so the Hermitian part of the argument is positive
    definite, as are the Hermitian parts of every pivot and Schur complement.
    Hence the sum of principal eigenvalue logs on the small diagonal blocks
    stays continuous even when the determinant crosses the negative real axis.
    """
    result = 0j
    while len(matrix) > 24:
        pivot, right = matrix[:24, :24], matrix[:24, 24:]
        result += np.log(np.linalg.eigvals(pivot)).sum()
        matrix = matrix[24:, 24:] - matrix[24:, :24] @ np.linalg.solve(pivot, right)
    return result + np.log(np.linalg.eigvals(matrix)).sum()


def correlation(ei, ef, j, k, kbt, times, derivative=None, *, operators=None, first=None):
    """Trace over squared oscillator overlaps, optionally with a momentum insertion.

    Integrating the two coherent-state wavefunctions gives the generating
    function F(z) = F(0) exp(z.B.z/2 + l.z). Contract two copies using
    complex Gaussian moments <z_i z_j*> = delta_ij, weighted by occupations
    Z. The real/imaginary Gaussian integrals have kernels I-/+sqrt(Z) B sqrt(Z).
    Optional operators map names to complex (constant, gradient) arrays for
    V(x)=constant+gradient@x in dimensionless initial coordinates. Return
    their unnormalized component-summed traces as an extra dictionary.
    A derivative on the initial wavefunction multiplies F by d + v.z.
    """
    # For explicit rotors retain both electronic contractions. Time
    # phases are common to bra and ket and must never be conjugated.
    if first is not None:
        for key, (c, _) in (operators or {}).items():
            first[key] = np.empty((2, len(times), len(c)), complex)
        if derivative is not None:
            first["ic"] = np.empty((2, len(times), 1), complex)
    n = len(ei)
    a = j * np.sqrt(ef[:, None] / ei)
    b = np.asarray(k) * SCALE * np.sqrt(ef)
    m = np.vstack([np.eye(n), a])
    p = m @ np.linalg.solve(m.T @ m, m.T)
    identity = np.eye(2*n)
    B = 2*p - identity
    l = np.sqrt(2) * (identity - p)[:, n:] @ b
    columns = [l[:, None]]
    insertions = {}
    if derivative is not None:
        d = derivative @ p[:n, n:] @ b
        v = np.sqrt(2) * (identity - p)[:, :n] @ derivative
        columns.append(v[:, None])
    traces = {}
    for key, (constant, gradient) in (operators or {}).items():
        if gradient.shape != (len(constant), n):
            raise ValueError(f"Invalid {key} operator dimensions")
        offset = constant - gradient @ p[:n, n:] @ b
        w = np.sqrt(2) * p[:, :n] @ gradient.T
        start = sum(c.shape[1] for c in columns)
        insertions[key] = offset, w, slice(start, start + len(constant))
        columns.append(w)
        traces[key] = np.empty(len(times), complex)
    factors = np.hstack(columns)
    weights = np.r_[np.exp(-ei / kbt), np.ones(n)]
    omega = np.r_[ei, -ef] / HB
    logs = np.empty(len(times), complex)
    ic = np.zeros(len(times), complex) if derivative is not None else None
    with threadpool_limits(limits=1, user_api="blas"):
        for idx, t in enumerate(times):
            z = weights * np.exp(1j * omega * t)
            zb = z[:, None] * B
            logdet = _trace_log(identity - zb @ zb)
            rhs = z[:, None]*factors
            solution = np.linalg.solve(identity - zb, rhs)
            mean = solution[:, 0]
            logs[idx] = l @ mean - .5*logdet
            if factors.shape[1] > 1:
                solution[:, 1:] += np.linalg.solve(identity + zb, rhs[:, 1:])
            if ic is not None:
                if first is not None:
                    first["ic"][:, idx, 0] = d + v @ mean
                ic[idx] = (d + v @ mean)**2 + .5*v @ solution[:, 1]
            for key, (offset, w, cols) in insertions.items():
                # Conjugate only electronic coefficients, never the time phases.
                bra = offset.conj() + w.conj().T @ mean
                ket = offset + w.T @ mean
                if first is not None:
                    first[key][:, idx] = bra, ket
                traces[key][idx] = bra @ ket + .5*np.sum(w.conj()*solution[:, cols])
    fc = np.exp(logs - logs[0])
    if not np.all(np.isfinite(fc)) or np.max(abs(fc)) > 1.00001:
        raise ValueError("Unstable FC trace")
    if first is not None:
        for value in first.values():
            value *= fc[None, :, None]
    result = fc, None if ic is None else fc*ic
    if operators is None:
        return result
    return (*result, {key: fc*value for key, value in traces.items()})


def density(pair, values, sigma):
    """Return the density of final minus initial vibrational energy in 1/eV."""
    dt = pair["dt"]
    t = np.arange(len(values))*dt
    window = np.exp(-.5*(sigma*t/HB)**2)
    if window[-1] > 1e-9:
        raise ValueError("Correlation too short for linewidth. Increase duration or sigma")
    # Hermitian continuation with zero padding for adequate interpolation.
    size = 8*len(t)
    freq = np.fft.rfftfreq(size, dt)*2*np.pi*HB
    # irfft gives the positive exponential convention, on a periodic grid.
    y = np.fft.irfft(values*window, n=size)*size*dt/(2*np.pi*HB)
    grid = (np.arange(size)-size//2)*(freq[1]-freq[0])
    y = np.fft.fftshift(y)
    if not np.all(np.isfinite(y)) or y.min() < -1e-7*max(y.max(), 0):
        raise ValueError("Unconverged correlation function")
    if np.max(abs(y[abs(grid) > .95*grid[-1]])) > 1e-7*y.max():
        raise ValueError("Vibrational density reaches Nyquist limit. Reduce dt")
    return grid, np.maximum(0., y)


def profile(pair, static, optical, kbt, key="corr"):
    """x = E_final - E_initial including the solvent centroid shift."""
    if optical > static + 1e-14:
        raise ValueError("FC solvent requires epsilon >= n**2")
    reorg = pair["chi"] * max(static-optical, 0)
    offset = pair["e00"] - static*pair["slope"] + reorg + pair.get("balance_shift", 0.)
    sigma = np.sqrt(pair["width"]**2 + 2*kbt*reorg)
    x, y = density(pair, pair[key], sigma)
    return x + offset, y, offset, sigma


def resonance(pair, static, optical, kbt, key="corr"):
    """Evaluate the Fourier integral at zero mismatch without interpolation."""
    x, _, gap, sigma = profile(pair, static, optical, kbt, key)
    if x[0] >= 0 or x[-1] <= 0:
        raise ValueError("Channel outside energy grid. Reduce dt")
    t = np.arange(len(pair[key]))*pair["dt"]/HB
    terms = pair[key]*np.exp(-1j*gap*t - .5*(sigma*t)**2)
    value = (terms[0].real/2 + np.sum(terms[1:].real))*pair["dt"]/(np.pi*HB)
    if value < -1e-8 * abs(terms[0]):
        raise ValueError("Negative FC density. Check convergence")
    scale = np.sum(abs(terms))*pair["dt"]/(np.pi*HB)
    if scale and value < 1e-12*scale:
        warnings.warn(f"{key} density at resonance below numerical resolution. "
                      "Reporting zero. Check time step, linewidth and tail convergence.")
        value = 0.
    return max(0., value), gap, sigma


def optical_band(pair, static, optical, kbt, emission=False):
    x, y, gap, sigma = profile(pair, static, optical, kbt, "ht_mu" if "ht_mu" in pair else "corr")
    if emission:
        x, y, gap = -x[::-1], y[::-1], -gap
    valid = np.flatnonzero((x > 0) & (y > y.max()*1e-12))
    if len(valid) < 2:
        raise ValueError("No accessible photon energies. Check vacuum references")
    sl = slice(valid[0], valid[-1]+1)
    return x[sl], y[sl], gap, sigma

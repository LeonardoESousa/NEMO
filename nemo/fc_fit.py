"""Reciprocal Duschinsky transformation in redundant internal coordinates."""

from itertools import combinations

import numpy as np
from scipy.linalg import polar, solve
from scipy.optimize import brentq
from threadpoolctl import threadpool_limits

from .tools import adjacency
from .vibronic import SCALE


def _coordinates(graph, *, with_axes=False):
    """Return shared coordinate and difference functions (angstroms, radians)."""
    bonds = np.array(np.where(np.triu(graph))).T
    neighbors = [np.flatnonzero(row) for row in graph]
    angles = np.array(
        [(i, j, k) for j, nn in enumerate(neighbors) for i, k in combinations(nn, 2)],
        dtype=int,
    ).reshape(-1, 3)
    torsions = np.array(
        [
            (i, j, k, l)
            for j, k in bonds
            for i in neighbors[j]
            for l in neighbors[k]
            if i != k and l != j and i != l
        ],
        dtype=int,
    ).reshape(-1, 4)

    def unit(v):
        return v / np.linalg.norm(v, axis=-1, keepdims=True)

    def dot(a, b):
        return np.sum(a * b, axis=-1)

    def values(x):
        i, j = bonds.T
        lengths = np.linalg.norm(x[i] - x[j], axis=-1)
        if np.any(lengths < 1e-8):
            raise ValueError("Coincident atoms in FC coordinates")
        i, j, k = angles.T
        cosine = dot(unit(x[i] - x[j]), unit(x[k] - x[j]))
        if np.any(abs(cosine) > 1 - 1e-10):
            raise ValueError("Linear bond angle requires Cartesian FC coordinates")
        i, j, k, l = torsions.T
        axis = unit(x[k] - x[j])
        a = np.cross(axis, x[i] - x[j])
        b = np.cross(axis, x[l] - x[k])
        phi = np.arctan2(dot(axis, np.cross(a, b)), dot(a, b))
        return np.r_[lengths, np.arccos(cosine), phi]

    def difference(a, b):
        delta = a - b
        if len(torsions):
            tail = delta[-len(torsions) :]
            tail[:] = np.arctan2(np.sin(tail), np.cos(tail))
        return delta

    if with_axes:
        return values, difference, torsions[:, 1:3]
    return values, difference


def _internal(minimum, values, difference):
    x = minimum.xyz
    step = 1e-5
    basis = np.eye(x.size).reshape(-1, *x.shape)
    jac = np.column_stack(
        [
            difference(values(x + step * e), values(x - step * e)) / (2 * step)
            for e in basis
        ]
    )
    w = jac @ (minimum.modes / np.repeat(np.sqrt(minimum.mass), 3)[:, None])
    if np.linalg.matrix_rank(w) != len(minimum.energy):
        raise ValueError(
            "Incomplete internal coordinates. Check connectivity or select Cartesian FC"
        )
    return values(x), w


def rotation(h, g, j):
    """Minimize the forward and reverse harmonic mapping errors at zero point.

    h, g are initial and final quanta in eV. The inverse map is the inverse
    of the forward Wilson map. Optimize on O(n) by preconditioned nonlinear
    conjugate gradients with a Cayley retraction and Armijo backtracking.
    """
    if np.linalg.cond(j) > 1e10:
        raise ValueError("Ill-conditioned internal-coordinate map")
    w = 0.25 * g[:, None] ** 2 / h
    z = 0.25 * h**2 / g[:, None]
    reverse = np.linalg.inv(j).T

    def cost(r):
        return np.sum(w * (r - j) ** 2 + z * (r - reverse) ** 2)

    weight = w + z
    target = w * j + z * reverse
    r = polar(target / weight)[0]
    value = cost(r)
    eye = np.eye(len(h))
    diag = (r**2).T @ weight
    pre = diag + diag.T
    previous = None
    for _ in range(800):
        grad = r.T @ (weight * r - target)
        skew = grad - grad.T
        p = skew / pre
        norm = np.sum(p * skew)
        if norm < 1e-14:
            return r, value
        if previous is None:
            direction = -p
        else:
            beta = max(0.0, np.sum(skew * (p - previous)) / last_norm)
            direction = -p + beta * direction
            if np.sum(direction * skew) >= 0:
                direction = -p
        previous, last_norm = p, norm
        change = r @ direction
        slope = -np.sum(skew * direction)
        curvature = 2 * np.sum(weight * change**2) - 2 * np.sum(
            (direction @ direction.T) * grad
        )
        step = min(2.0, slope / max(curvature, 1e-30))
        for _ in range(35):
            trial = r + solve((eye - 0.5 * step * direction).T, (step * change).T).T
            new = cost(trial)
            if new <= value - 0.0001 * step * slope:
                r, value = trial, new
                break
            step *= 0.5
        else:
            break
    raise ValueError("Zero-point FC rotation did not converge")


def displacement(h, g, r, ka, kb, lambda_a, lambda_b):
    """Fit one K to both SP energies. ka and kb point from B to A.

    In energy coordinates x = g*K*SCALE/sqrt(2), the constraints are
    ||x||² = lambda_b and ||diag(h) R.T diag(1/g) x||² = lambda_a.
    The least-squares projection onto these two surfaces reduces in the
    singular vector basis to a scalar Lagrange multiplier.
    """
    if not np.isfinite([lambda_a, lambda_b]).all() or min(lambda_a, lambda_b) < 0:
        raise ValueError(
            "Negative or invalid SP relaxation. Check state identities and energies"
        )
    if max(lambda_a, lambda_b) == 0:
        return np.zeros_like(g)
    if min(lambda_a, lambda_b) == 0:
        raise ValueError("Only one SP relaxation is zero. Check minima")
    scale = SCALE / np.sqrt(2)
    u, d, vt = np.linalg.svd(h[:, None] * r.T / g)
    c = vt @ (g * kb * scale) + d * (u.T @ (h * ka * scale))
    w = d**2
    ratio = lambda_a / lambda_b

    def normalize(x):
        if np.linalg.norm(x) == 0:
            raise ValueError("SP constraints leave displacement direction undetermined")
        return x / np.linalg.norm(x) * np.sqrt(lambda_b)

    if w.min() < ratio < w.max() and not np.isclose(
        w.min(), w.max(), rtol=1e-12, atol=0
    ):

        def solution(t):
            return normalize(c / (1 + t * (w - ratio)))

        lo = -(1 - 1e-11) / (w.max() - ratio)
        hi = (1 - 1e-11) / (ratio - w.min())
        try:
            t = brentq(lambda t: w @ (solution(t) ** 2) - lambda_a, lo, hi, xtol=5e-15)
        except ValueError as exc:
            raise ValueError(
                "Cannot determine a unique reciprocal SP displacement"
            ) from exc
        x = solution(t)
    else:
        active = np.isclose(w, ratio, atol=0, rtol=1e-9)
        if not active.any():
            raise ValueError(
                "Incompatible SP relaxation ratio for this rotation. Check roots or select Cartesian FC"
            )
        x = normalize(c * active)
    k = vt.T @ x / (scale * g)
    actual = [np.sum((h * (r.T @ k) * scale) ** 2), np.sum((g * k * scale) ** 2)]
    if not np.allclose(actual, [lambda_a, lambda_b], rtol=1e-8, atol=1e-10):
        raise ValueError("Reciprocal SP displacement failed energy checks")
    return k


@threadpool_limits.wrap(limits=1, user_api="blas")
def transform(a, b, lambda_a, lambda_b):
    """Return R, K and mapping cost. lambda_a = E_a(B) - E_a(A)."""
    if a.atoms != b.atoms or not np.allclose(a.mass, b.mass, atol=0.005):
        raise ValueError("Inconsistent atoms, order or isotope masses")
    graph = adjacency(a.xyz, a.atoms)
    if not np.array_equal(graph, adjacency(b.xyz, b.atoms)):
        raise ValueError("Connectivity differs between FC minima")
    values, difference = _coordinates(graph)
    qa, wa = _internal(a, values, difference)
    qb, wb = _internal(b, values, difference)
    inverse = np.linalg.pinv(wb)
    j = inverse @ wa
    kb = inverse @ difference(qa, qb)
    r, cost = rotation(a.energy, b.energy, j)
    ka = np.linalg.solve(j, kb)
    k = displacement(a.energy, b.energy, r, ka, kb, lambda_a, lambda_b)
    return r, k, cost

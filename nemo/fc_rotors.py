"""Periodic rotor variances and a coupled effective Hessian in normal coordinates."""
from dataclasses import replace
import numpy as np
from threadpoolctl import threadpool_limits

from . import fc_fit, tools
from .vibronic import SCALE


def axes(m, methyl_only=False):
    """Average Wilson rows for dihedrals sharing a rotatable central bond."""
    graph = tools.adjacency(m.xyz, m.atoms)
    bonds, orders = [], []
    for i, j, left, right in tools._find_rotatable_bonds(m.xyz, m.atoms, graph):
        methyl = any(sorted(m.atoms[k] for k in side) == ["C", "H", "H", "H"]
                     for side in (left, right))
        if methyl or not methyl_only:
            bonds.append((i, j))
            orders.append(3 if methyl else 1)
    if not bonds:
        return bonds, np.empty(0, int), np.empty((0, len(m.energy)))
    values, diff, centers = fc_fit._coordinates(graph, with_axes=True)
    _, w = fc_fit._internal(m, values, diff)
    dihedrals = w[len(w)-len(centers):]
    a = np.array([dihedrals[np.all(centers == ij, axis=1)].mean(axis=0)
                  for ij in bonds])
    if not np.all(np.isfinite(a)) or np.linalg.matrix_rank(a) != len(bonds):
        raise ValueError("Dependent rotor angles. Check connectivity and geometry")
    return bonds, np.array(orders), a


def grid(inertia, symmetry, factor):
    """Odd periodic Fourier grid. Resolve equivalent wells equally."""
    half = int(np.ceil(factor*(np.sqrt(2*SCALE**2*inertia*1.25)+12)/symmetry))*symmetry + 1
    count = 2*half+1
    theta = (np.arange(count)-half)*2*np.pi/count
    momentum = np.fft.fftfreq(count, 1/count)
    # Circulant kinetic matrix, before dividing by the inertia.
    column = np.fft.ifft(momentum**2).real/(2*SCALE**2)
    idx = np.arange(count)
    return theta, column[idx[:, None]-idx], momentum


def variance(inertia, stiffness, symmetry, kbt, factor=2):
    """Thermal angular second moment folded into the nearest equivalent well."""
    theta, kinetic, _ = grid(inertia, symmetry, factor)
    potential = stiffness*(1-np.cos(symmetry*theta))/symmetry**2
    en, vec = np.linalg.eigh(kinetic/inertia + np.diag(potential))
    weights = np.exp(-(en-en[0])/kbt)
    prob = vec**2 @ (weights/weights.sum())
    return prob @ (np.angle(np.exp(1j*symmetry*theta))/symmetry)**2


def match(energy, a, targets, kbt):
    """Adjust only angular stiffnesses, preserving all cross blocks.

    A maps mass-weighted displacements to angles. A.T diag(delta) A
    vanishes against any vector in ker(A), including in cross terms.
    """
    base = np.diag((SCALE*energy)**2)

    def evaluate(delta):
        h, rotation = np.linalg.eigh(base + (a.T*delta) @ a)
        if h.min() <= 0:
            raise ValueError("Nonpositive rotor Hessian")
        quanta = np.sqrt(h)/SCALE
        w = a @ rotation
        v = 1/(2*SCALE**2*quanta*np.tanh(quanta/(2*kbt)))
        return w**2 @ v, quanta, rotation, w, h, v

    delta = np.zeros(len(a))
    for _ in range(60):
        var, quanta, rotation, w, h, v = evaluate(delta)
        error = np.linalg.norm(np.log(var/targets))
        if error < 1e-8:
            return quanta, rotation, delta
        # Divided difference of the quantum covariance, with the
        # derivative limit for degenerate and nearly degenerate modes.
        x = quanta/kbt
        thermal = 2*x*np.exp(-x)/(-np.expm1(-2*x))
        slope = -v/(2*h)*(1+thermal)
        div = np.divide(v[:, None]-v, h[:, None]-h,
                        out=(slope[:, None]+slope)/2,
                        where=~np.isclose(h[:, None], h, rtol=1e-7, atol=0))
        jac = np.stack([np.diag(w @ (div*np.outer(u, u)) @ w.T) for u in w])
        step = np.linalg.solve(jac, targets-var)
        for t in .5**np.arange(30):
            try:
                trial = evaluate(delta+t*step)[0]
            except ValueError:
                continue
            if np.linalg.norm(np.log(trial/targets)) < error:
                delta += t*step
                break
        else:
            break
    raise ValueError("Could not match thermal rotor variances with a positive Hessian")


@threadpool_limits.wrap(limits=1, user_api="blas")
def coupled(m, kbt):
    bonds, orders, a = axes(m)
    if not bonds:
        return m, bonds
    inertia = np.sum(np.linalg.pinv(a)**2, axis=0)
    # Inverse diagonal compliance includes relaxation of every other coordinate.
    stiffness = 1/np.sum((a/(SCALE*m.energy))**2, axis=1)
    targets = np.array([variance(i, k, n, kbt) for i, k, n in zip(inertia, stiffness, orders)])
    energy, rotation, _ = match(m.energy, a, targets, kbt)
    return replace(m, energy=energy, modes=m.modes @ rotation), bonds

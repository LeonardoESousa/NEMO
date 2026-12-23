#!/usr/bin/env python3
import os
import subprocess
import sys
import time
import warnings
import requests
from importlib.metadata import version
from subprocess import Popen
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
import nemo.parser

LIGHT_SPEED = nemo.parser.LIGHT_SPEED
HBAR_EV = nemo.parser.HBAR_EV
HBAR_J = nemo.parser.HBAR_J
BOLTZ_EV = nemo.parser.BOLTZ_EV
E_CHARGE = nemo.parser.E_CHARGE
MASS_E = nemo.parser.MASS_E
EPSILON_0 = nemo.parser.EPSILON_0

###############################################################

def distance_matrix(geom):
    n_atoms = np.shape(geom)[0]
    matrix = np.zeros((n_atoms, n_atoms))

    for ind in range(n_atoms):
        distances = geom - geom[ind, :]
        matrix[ind, :] = np.sqrt(
            np.sum(np.square(distances), axis=1)
        )

    return matrix


def adjacency(geom, atoms):
    covalent_radii = {
        '1': 0.31,  'H': 0.31,
        '2': 0.28,  'He': 0.28,
        '3': 1.28,  'Li': 1.28,
        '4': 0.96,  'Be': 0.96,
        '5': 0.84,  'B': 0.84,
        '6': 0.76,  'C': 0.76,
        '7': 0.71,  'N': 0.71,
        '8': 0.66,  'O': 0.66,
        '9': 0.57,  'F': 0.57,
        '10': 0.58, 'Ne': 0.58,
        '11': 1.66, 'Na': 1.66,
        '12': 1.41, 'Mg': 1.41,
        '13': 1.21, 'Al': 1.21,
        '14': 1.11, 'Si': 1.11,
        '15': 1.07, 'P': 1.07,
        '16': 1.05, 'S': 1.05,
        '17': 1.02, 'Cl': 1.02,
        '18': 1.06, 'Ar': 1.06,
        '19': 2.03, 'K': 2.03,
        '20': 1.76, 'Ca': 1.76,
        '21': 1.70, 'Sc': 1.70,
        '22': 1.60, 'Ti': 1.60,
        '23': 1.53, 'V': 1.53,
        '24': 1.39, 'Cr': 1.39,
        '25': 1.61, 'Mn': 1.61,
        '26': 1.52, 'Fe': 1.52,
        '27': 1.50, 'Co': 1.50,
        '28': 1.24, 'Ni': 1.24,
        '29': 1.32, 'Cu': 1.32,
        '30': 1.22, 'Zn': 1.22,
        '31': 1.22, 'Ga': 1.22,
        '32': 1.20, 'Ge': 1.20,
        '33': 1.19, 'As': 1.19,
        '34': 1.20, 'Se': 1.20,
        '35': 1.20, 'Br': 1.20,
        '36': 1.16, 'Kr': 1.16,
        '37': 2.20, 'Rb': 2.20,
        '38': 1.95, 'Sr': 1.95,
        '39': 1.90, 'Y': 1.90,
        '40': 1.75, 'Zr': 1.75,
        '41': 1.64, 'Nb': 1.64,
        '42': 1.54, 'Mo': 1.54,
        '43': 1.47, 'Tc': 1.47,
        '44': 1.46, 'Ru': 1.46,
        '45': 1.42, 'Rh': 1.42,
        '46': 1.39, 'Pd': 1.39,
        '47': 1.45, 'Ag': 1.45,
        '48': 1.44, 'Cd': 1.44,
        '49': 1.42, 'In': 1.42,
        '50': 1.39, 'Sn': 1.39,
        '51': 1.39, 'Sb': 1.39,
        '52': 1.38, 'Te': 1.38,
        '53': 1.39, 'I': 1.39,
        '54': 1.40, 'Xe': 1.40,
    }

    dist_matrix = distance_matrix(geom)
    adj_matrix = np.zeros(np.shape(dist_matrix))

    # Connectivity matrix
    for i in range(np.shape(dist_matrix)[0]):
        for j in range(i + 1, np.shape(dist_matrix)[1]):
            r_e = (
                covalent_radii[atoms[i]]
                + covalent_radii[atoms[j]]
                + 0.4
            )

            if dist_matrix[i, j] < r_e:
                adj_matrix[i, j] = adj_matrix[j, i] = 1

    return adj_matrix


##WRITES ATOMS AND XYZ COORDS TO FILE##########################
def write_input(atomos, geometry, header, bottom, file):
    with open(file, "w", encoding="utf-8") as input_file:
        input_file.write(header)
        for i, atomo in enumerate(atomos):
            texto = f"{atomo:2s}  {geometry[i,0]:.7f}  {geometry[i,1]:.7f}  {geometry[i,2]:.7f}\n"
            input_file.write(texto)
        input_file.write(bottom + "\n")


###############################################################


##CHECKS FOR EXISTING GEOMETRIES###############################
def start_counter():
    files = [
        file
        for file in os.listdir("Geometries")
        if ".com" in file and "Geometr" in file
    ]
    return len(files)


###############################################################


def _is_hydrogen(atom):
    return str(atom).strip().upper() in ("1", "H")


def _fragment_after_cut(adj, atom_a, atom_b):
    """Return the smaller fragment made by cutting atom_a--atom_b.

    Ring bonds return None because cutting them does not split the graph.
    """
    stack = [atom_b]
    seen = {atom_b}

    while stack:
        atom = stack.pop()
        for neighbor in np.flatnonzero(adj[atom]):
            if ((atom == atom_a and neighbor == atom_b) or
                    (atom == atom_b and neighbor == atom_a)):
                continue
            if neighbor not in seen:
                seen.add(int(neighbor))
                stack.append(int(neighbor))

    if atom_a in seen:
        return None

    other = set(range(len(adj))) - seen
    fragment = seen if len(seen) <= len(other) else other
    return np.asarray(sorted(fragment), dtype=int)


def _rotation_field(geom, atom_a, atom_b, atoms):
    """Cartesian derivative, in Angstrom/radian, for an axial rotation."""
    field = np.zeros_like(geom, dtype=float)
    axis = geom[atom_b] - geom[atom_a]
    axis_length = np.linalg.norm(axis)
    if axis_length == 0:
        return field

    axis /= axis_length
    field[atoms] = np.cross(axis, geom[atoms] - geom[atom_a])
    return field


def _find_rotatable_bonds(geom, atomos, adj):
    """Return acyclic, non-terminal heavy-atom bonds and their two sides."""
    degrees = np.sum(adj, axis=1)
    bonds = []

    for atom_a in range(len(geom)):
        for atom_b in range(atom_a + 1, len(geom)):
            if not adj[atom_a, atom_b]:
                continue
            if _is_hydrogen(atomos[atom_a]) or _is_hydrogen(atomos[atom_b]):
                continue
            if degrees[atom_a] <= 1 or degrees[atom_b] <= 1:
                continue

            fragment = _fragment_after_cut(adj, atom_a, atom_b)
            if fragment is not None:
                other = np.setdiff1d(np.arange(len(geom)), fragment)
                bonds.append((atom_a, atom_b, fragment, other))

    return bonds


def _canonical_torsion(geom, atom_a, atom_b, fragment, other,
                       atomic_masses=None):
    """Return the minimum-norm field for one radian of relative rotation."""
    fragment_field = _rotation_field(
        geom, atom_a, atom_b, fragment
    )
    other_field = _rotation_field(geom, atom_a, atom_b, other)
    weights = (np.ones(len(geom)) if atomic_masses is None
               else np.asarray(atomic_masses))[:, None]
    fragment_norm = np.sum(weights * fragment_field * fragment_field)
    other_norm = np.sum(weights * other_field * other_field)
    total = fragment_norm + other_norm
    if total == 0:
        return None

    # These counterrotations differ by exactly one radian. Their weights give
    # the smallest mass-weighted displacement among such counterrotations.
    fragment_weight = other_norm / total
    other_weight = fragment_norm / total
    field = (
        fragment_weight * fragment_field
        - other_weight * other_field
    )
    rotor = (
        atom_a, atom_b, fragment, other,
        fragment_weight, other_weight
    )
    return field, rotor


def _sampling_atomic_masses(atomos, freqlog):
    """Use printed Gaussian or Q-Chem isotope masses, otherwise standard atomic weights.

    For isotope calculations without printed masses, supply the
    atomic_masses argument to sample_geometries (amu, in geometry order).
    """
    import re
    printed = []
    qchem_masses = []
    with open(freqlog, encoding="utf-8") as handle:
        for line in handle:
            if "Has Mass" in line:
                fields = line.split()
                if len(fields) >= 7 and fields[0] == "Atom" and fields[2] == "Element":
                    qchem_masses.append((int(fields[1]), fields[3], float(fields[6])))
            match = re.search(r"Atom\s+\d+\s+has atomic number\s+\d+"
                              r"\s+and mass\s+([\d.EeDd+-]+)", line)
            if match:
                printed.append(float(match[1].replace("D", "E")))
                if len(printed) == len(atomos):
                    return np.asarray(printed)
    if qchem_masses:
        rows = qchem_masses[-len(atomos):]
        if [(i, symbol) for i, symbol, _ in rows] != list(enumerate(atomos, 1)):
            raise ValueError("Q-Chem atomic masses do not match the frequency geometry")
        return np.array([mass for _, _, mass in rows])
    symbols = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca "
               "Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr "
               "Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
    weights = [1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007,
               15.999, 18.998, 20.180, 22.990, 24.305, 26.982, 28.085,
               30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956,
               47.867, 50.942, 51.996, 54.938, 55.845, 58.933, 58.693,
               63.546, 65.38, 69.723, 72.630, 74.922, 78.971, 79.904,
               83.798, 85.468, 87.62, 88.906, 91.224, 92.906, 95.95,
               98.0, 101.07, 102.906, 106.42, 107.868, 112.414, 114.818,
               118.710, 121.760, 127.60, 126.904, 131.293]
    lookup = dict(zip(symbols, weights))
    lookup.update({str(i + 1): value for i, value in enumerate(weights)})
    return np.array([lookup[str(atom).strip()] for atom in atomos])


def _rigid_basis(geom, atomic_masses):
    """Orthonormal translations/rotations in mass-weighted Cartesian space."""
    centered = geom - np.average(geom, axis=0, weights=atomic_masses)
    root_mass = np.repeat(np.sqrt(atomic_masses), 3)
    fields = [np.tile(axis, (len(geom), 1)).ravel() for axis in np.eye(3)]
    fields += [np.cross(axis, centered).ravel() for axis in np.eye(3)]
    left, values, _ = np.linalg.svd(root_mass[:, None] * np.column_stack(fields),
                                  full_matrices=False)
    return left[:, values > values[0] * 1e-10]


def _align_geometry(geom, reference, atomic_masses):
    """Remove the overall translation/rotation introduced by finite torsions."""
    center = np.average(geom, axis=0, weights=atomic_masses)
    target_center = np.average(reference, axis=0, weights=atomic_masses)
    source = geom - center
    target = reference - target_center
    left, _, right = np.linalg.svd((source * atomic_masses[:, None]).T @ target)
    correction = np.eye(3)
    correction[-1, -1] = np.linalg.det(left @ right)
    return source @ (left @ correction @ right) + target_center


def _build_torsional_subspace(geom, atomos, adj, freqs, normal_coord,
                              cutoff_cm=100.0, svd_cutoff=1e-8,
                              atomic_masses=None, scales=None,
                              min_angle=0.15):
    """Fit torsional fields in the mass metric, excluding rigid-body motion.

    Without atomic_masses, retain the legacy Cartesian helper convention.
    Additional modes can qualify through torsional character and amplitude.
    """
    cutoff = (np.inf if cutoff_cm is None else
              cutoff_cm * LIGHT_SPEED * 100 * 2 * np.pi)
    low_modes = np.flatnonzero(
        (freqs > 0) & ((freqs <= cutoff) |
                       (scales is not None and min_angle is not None))
    )
    low_modes = low_modes[
        np.all(np.isfinite(normal_coord[:, :, low_modes]), axis=(0, 1))
    ]

    fields = []
    rotors = []
    for atom_a, atom_b, fragment, other in _find_rotatable_bonds(
            geom, atomos, adj):
        result = _canonical_torsion(
            geom, atom_a, atom_b, fragment, other, atomic_masses
        )
        if result is not None:
            field, rotor = result
            fields.append(field.reshape(-1))
            rotors.append(rotor)

    if len(low_modes) == 0 or not fields:
        return {
            "low_modes": low_modes,
            "residual_modes": normal_coord[:, :, low_modes].copy(),
            "angle_from_q": np.zeros((0, len(low_modes))),
            "rotors": [],
            "singular_values": np.array([]),
        }

    torsion_matrix = np.column_stack(fields)
    mode_matrix = normal_coord[:, :, low_modes].reshape(
        -1, len(low_modes)
    )
    mass = (np.ones(len(geom)) if atomic_masses is None
            else np.asarray(atomic_masses))
    root_mass = np.repeat(np.sqrt(mass), 3)
    weighted_torsions = root_mass[:, None] * torsion_matrix
    field_scale = np.linalg.norm(weighted_torsions)
    weighted_modes = root_mass[:, None] * mode_matrix
    if atomic_masses is not None:
        rigid = _rigid_basis(geom, mass)
        weighted_torsions -= rigid @ (rigid.T @ weighted_torsions)
        weighted_modes -= rigid @ (rigid.T @ weighted_modes)
        torsion_matrix = weighted_torsions / root_mass[:, None]
    left, singular_values, right_t = np.linalg.svd(
        weighted_torsions, full_matrices=False
    )
    # Do not invert roundoff from a field that is purely rigid-body motion.
    threshold = max(svd_cutoff * singular_values[0], 1e-12 * field_scale)
    inverse = np.zeros_like(singular_values)
    inverse[singular_values > threshold] = (
        1.0 / singular_values[singular_values > threshold]
    )
    pseudoinverse = (right_t.T * inverse).dot(left.T)
    angle_from_q = pseudoinverse.dot(weighted_modes)
    if scales is not None and min_angle is not None:
        projected = weighted_torsions @ angle_from_q
        norm2 = np.sum(weighted_modes ** 2, axis=0)
        fraction = np.sum(projected ** 2, axis=0) / np.maximum(norm2, 1e-30)
        angular_sd = np.max(np.abs(angle_from_q) * scales[low_modes], axis=0)
        selected = ((freqs[low_modes] <= cutoff) |
                    ((fraction >= 0.5) & (angular_sd >= min_angle)))
        low_modes = low_modes[selected]
        mode_matrix = mode_matrix[:, selected]
        angle_from_q = angle_from_q[:, selected]
    residual_matrix = mode_matrix - torsion_matrix.dot(angle_from_q)

    return {
        "low_modes": low_modes,
        "residual_modes": residual_matrix.reshape(
            len(geom), 3, len(low_modes)
        ),
        "angle_from_q": angle_from_q,
        "rotors": rotors,
        "singular_values": singular_values,
        "atomic_masses": atomic_masses,
    }


def _rotate_fragment(geom, atom_a, atom_b, fragment, angle):
    """Rotate one fragment around atom_a--atom_b using Rodrigues' formula."""
    axis = geom[atom_b] - geom[atom_a]
    axis_length = np.linalg.norm(axis)
    if axis_length == 0:
        return
    axis /= axis_length
    relative = geom[fragment] - geom[atom_a]

    cosine = np.cos(angle)
    sine = np.sin(angle)
    rotated = (
        relative * cosine
        + np.cross(axis, relative) * sine
        + np.outer(relative.dot(axis), axis) * (1.0 - cosine)
    )
    geom[fragment] = geom[atom_a] + rotated


def _sampling_geometry_valid(geometry, reference, atomos, adj,
                             bond_tolerance=0.35):
    """Connectivity plus a broad relative bond-length guard, not an energy test."""
    if not np.all(np.isfinite(geometry)):
        return False
    if bond_tolerance is not None:
        i, j = np.where(np.triu(adj, 1))
        lengths = np.linalg.norm(geometry[i] - geometry[j], axis=1)
        original = np.linalg.norm(reference[i] - reference[j], axis=1)
        if np.any(np.abs(lengths / original - 1.0) > bond_tolerance):
            return False
    # Also rejects new nonbonded contacts within the covalent-distance cutoff.
    return np.array_equal(adj, adjacency(geometry, atomos))


def sample_single_geometry(args):
    (geom, atomos, old, scales, normal_coord, torsion_model,
     random_seed, max_attempts) = args
    rng = np.random.RandomState(random_seed)
    low_modes = torsion_model["low_modes"]
    high_modes = np.setdiff1d(np.arange(len(scales)), low_modes)

    for rejected_geoms in range(max_attempts):
        start_geom = geom.copy()
        qs = rng.normal(loc=0.0, scale=scales)
        if len(high_modes):
            start_geom += np.sum(
                qs[high_modes].reshape(1, 1, -1)
                * normal_coord[:, :, high_modes], axis=2
            )
        if len(low_modes):
            start_geom += np.sum(
                qs[low_modes].reshape(1, 1, -1)
                * torsion_model["residual_modes"], axis=2
            )

        before_rotation = start_geom.copy()
        angles = torsion_model["angle_from_q"].dot(qs[low_modes])
        for angle, rotor in zip(angles, torsion_model["rotors"]):
            (atom_a, atom_b, fragment, other,
             fragment_weight, other_weight) = rotor
            _rotate_fragment(
                start_geom, atom_a, atom_b, fragment,
                fragment_weight * angle
            )
            _rotate_fragment(
                start_geom, atom_a, atom_b, other,
                -other_weight * angle
            )

        atomic_masses = torsion_model.get("atomic_masses")
        if len(angles) and atomic_masses is not None:
            start_geom = _align_geometry(start_geom, before_rotation, atomic_masses)

        if _sampling_geometry_valid(
                start_geom, geom, atomos, old,
                torsion_model.get("bond_tolerance", 0.35)):
            return start_geom, qs.reshape(1, -1), rejected_geoms

    raise RuntimeError(
        "Could not sample a finite geometry passing connectivity and bond checks "
        "after {} attempts".format(max_attempts)
    )


def _archive_modes(text, geom, atoms, masses, printed):
    """Return Gaussian archive modes in the sampling frame, or None if absent."""
    marker = r"1\1\GINC-"
    if marker not in text:
        return None
    archive = "".join(text.rsplit(marker, 1)[1].split()).split("\\\\")
    if len(archive) < 6 or "NImag=" not in archive[4]:
        return None
    rows = [line.split(",") for line in archive[3].split("\\")[1:]]
    if [row[0].split("(")[0] for row in rows] != list(atoms):
        raise ValueError("Gaussian archive atom order differs from the frequency geometry")
    xyz = np.array([row[-3:] for row in rows], dtype=float)
    # Force constants are in the archive frame, often NOT Standard orientation.
    x = xyz - xyz.mean(axis=0)
    y = geom - geom.mean(axis=0)
    u, _, vt = np.linalg.svd(x.T @ y)
    u[:, -1] *= np.linalg.det(u @ vt)
    rotation = u @ vt
    if not np.allclose(x @ rotation, y, atol=1e-5, rtol=0):
        raise ValueError("Gaussian archive geometry does not match the sampling geometry")

    size = xyz.size
    packed = archive[5].replace("D", "E").split(",")
    if len(packed) != size * (size + 1) // 2:
        return None
    force = np.zeros((size, size))
    force[np.tril_indices(size)] = np.asarray(packed, dtype=float)
    force += np.tril(force, -1).T
    if not np.all(np.isfinite(force)):
        raise ValueError("Nonfinite Gaussian archive force constants")

    return _hessian_modes(force, xyz, masses, printed, rotation, "Gaussian archive")


def _hessian_modes(force, xyz, masses, printed, rotation, source, mass_scales=(1.,)):
    """Project a Cartesian force matrix in Hartree/bohr² and check its spectrum."""
    from scipy.constants import physical_constants

    # Project translations and rotations out before diagonalization, including
    # for linear molecules where there are only five rigid directions.
    rigid = _rigid_basis(xyz, masses)
    basis = np.linalg.qr(rigid, mode="complete")[0][:, rigid.shape[1]:]
    root_mass = np.repeat(np.sqrt(masses), 3)
    cart = basis / root_mass[:, None]
    eig, vec = np.linalg.eigh(cart.T @ force @ cart)
    hartree = physical_constants["Hartree energy"][0]
    bohr = physical_constants["Bohr radius"][0]
    omega = np.sqrt(np.abs(eig) * hartree / nemo.parser.AMU) / bohr
    for scale in mass_scales:
        if (np.all(eig > 0) and omega.shape == printed.shape and
                np.allclose(omega * np.sqrt(scale), printed,
                            atol=0.5 * 2*np.pi*LIGHT_SPEED*100, rtol=2e-5)):
            omega *= np.sqrt(scale)
            break
    else:
        raise ValueError(f"{source} Hessian disagrees with printed frequencies. "
                         "Check masses and use a single complete frequency job.")

    modes = cart @ vec
    norms = np.linalg.norm(modes, axis=0)
    reduced = nemo.parser.AMU / norms**2
    modes = (modes / norms).T.reshape(-1, len(xyz), 3) @ rotation
    return omega, reduced, modes.transpose(1, 2, 0)


def _sampling_modes(freqlog, geom, atoms, atomic_masses, freqs, reduced, progress):
    software = nemo.parser.check_software(freqlog)
    if software == "QChem":
        from . import qchem_hessian

        with open(freqlog, encoding="utf-8") as handle:
            text = handle.read()
        result = qchem_hessian.read_force(text, atomic_masses)
        if result is not None:
            force, weighted, label = result
            if not np.all(np.isfinite(force)) or not np.allclose(force, force.T, atol=1e-8):
                raise ValueError("Invalid or asymmetric Q-Chem Hessian")
            modes = _hessian_modes(
                (force + force.T) / 2, geom, atomic_masses, freqs, np.eye(3),
                "Q-Chem", qchem_hessian.mass_scales() if weighted else (1.,))
            if progress:
                print(f"Normal modes: Q-Chem Hessian ({len(freqs)} modes, {label})")
            return modes
        warnings.warn("No Q-Chem frequency Hessian found. Sampling rounded normal "
                      "modes. Request VIBMAN_PRINT 4 for Hessian output.",
                      RuntimeWarning, stacklevel=3)
    elif software == "Gaussian":
        with open(freqlog, encoding="utf-8") as handle:
            text = handle.read()
        result = _archive_modes(text, geom, atoms, atomic_masses, freqs)
        if result is not None:
            if progress:
                print(f"Normal modes: Gaussian archive Hessian ({len(freqs)} modes)")
            return result
        if "Coord Atom Element:" in text:
            if progress:
                print("Normal modes: Gaussian HPModes table")
        else:
            warnings.warn("No complete Gaussian archive Hessian or HPModes table. "
                          "Sampling rounded normal modes.", RuntimeWarning, stacklevel=3)
    return freqs, reduced, nemo.parser.pega_modos(geom, freqlog)


def sample_geometries(freqlog, num_geoms, temp, show_progress=False,
                      rotor_cutoff=100.0, rotor_svd_cutoff=1e-8,
                      seed=None, max_attempts=10000, atomic_masses=None,
                      rotor_min_angle=0.15, bond_tolerance=0.35, *,
                      return_metadata=False):
    """Sample harmonic amplitudes with a finite-rotation torsional correction.

    Gaussian and Q-Chem logs use available frequency Hessians before printed modes.
    return_metadata: append angular frequencies (rad/s) and reduced masses (kg).
    atomic_masses: optional per-atom masses in amu (e.g. isotope overrides).
    rotor_min_angle: above-cutoff modes qualify when >=50% torsional and any
        rotor has >= this one-sigma amplitude in radians; None disables this.
    rotor_cutoff: cm^-1; None projects all modes, 0 with rotor_min_angle=None
        disables torsional treatment.
    bond_tolerance: allowed fractional bond-length change; None disables this
        guard, but retains connectivity rejection. Rejection conditions the
        distribution; this is not an anharmonic/hindered-rotor Boltzmann sampler.
    """
    for name, value in (("num_geoms", num_geoms), ("max_attempts", max_attempts)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(name + " must be a positive integer")
    if not np.isfinite(temp) or temp < 0:
        raise ValueError("Temperature must be finite and nonnegative")
    if rotor_cutoff is not None and (not np.isfinite(rotor_cutoff) or rotor_cutoff < 0):
        raise ValueError("rotor_cutoff must be nonnegative or None")
    if not np.isfinite(rotor_svd_cutoff) or not 0 < rotor_svd_cutoff < 1:
        raise ValueError("rotor_svd_cutoff must lie strictly between 0 and 1")
    if rotor_min_angle is not None and (not np.isfinite(rotor_min_angle) or rotor_min_angle <= 0):
        raise ValueError("rotor_min_angle must be positive or None")
    if bond_tolerance is not None and (not np.isfinite(bond_tolerance) or not 0 < bond_tolerance < 1):
        raise ValueError("bond_tolerance must lie strictly between 0 and 1, or be None")
    geom, atomos = nemo.parser.pega_geom(freqlog)
    freqs, masses = nemo.parser.pega_freq(freqlog)
    geom = np.asarray(geom, dtype=float)
    freqs, masses = np.asarray(freqs), np.asarray(masses)
    if geom.shape != (len(atomos), 3) or not len(atomos) or not np.all(np.isfinite(geom)):
        raise ValueError("Invalid reference geometry")
    if (freqs.ndim != 1 or not len(freqs) or masses.shape != freqs.shape or
            not np.all(np.isfinite(freqs)) or np.any(freqs <= 0) or
            not np.all(np.isfinite(masses)) or np.any(masses <= 0)):
        raise ValueError("Sampling requires finite, strictly positive frequencies and reduced masses")
    if atomic_masses is None:
        atomic_masses = _sampling_atomic_masses(atomos, freqlog)
    atomic_masses = np.asarray(atomic_masses, dtype=float)
    if (atomic_masses.shape != (len(atomos),) or
            not np.all(np.isfinite(atomic_masses)) or np.any(atomic_masses <= 0)):
        raise ValueError("atomic_masses must contain one positive finite mass per atom")
    freqs, masses, normal_coord = _sampling_modes(
        freqlog, geom, atomos, atomic_masses, freqs, masses, show_progress)
    normal_coord = np.asarray(normal_coord)
    if (normal_coord.shape != (len(atomos), 3, len(freqs)) or
            not np.all(np.isfinite(normal_coord)) or
            np.any(np.linalg.norm(normal_coord, axis=(0, 1)) == 0)):
        raise ValueError("Normal modes are missing, nonfinite, zero, or have inconsistent dimensions")
    distances = distance_matrix(geom)
    if np.any(distances[np.triu_indices(len(geom), 1)] <= 1e-10):
        raise ValueError("Reference geometry contains coincident atoms")
    old = adjacency(geom, atomos)

    if temp == 0:
        temp_factor = 1.0
    else:    
        temp_factor = np.tanh(HBAR_EV * freqs / (2 * BOLTZ_EV * temp))
    
    scales = 1e10 * np.sqrt(
        HBAR_J / (2 * masses * freqs * temp_factor))
    if not np.all(np.isfinite(scales)):
        raise ValueError("Nonfinite Wigner amplitudes; check frequencies and temperature")

    torsion_model = _build_torsional_subspace(
        geom, atomos, old, freqs, normal_coord,
        cutoff_cm=rotor_cutoff, svd_cutoff=rotor_svd_cutoff,
        atomic_masses=atomic_masses, scales=scales, min_angle=rotor_min_angle
    )
    torsion_model["bond_tolerance"] = bond_tolerance
    random = np.random.RandomState(seed)
    seeds = random.randint(0, 2**31 - 1, size=num_geoms)
    args = [
        (geom, atomos, old, scales, normal_coord, torsion_model,
         int(random_seed), max_attempts)
        for random_seed in seeds
    ]

    if show_progress and torsion_model["rotors"]:
        print("Torsional subspace: {} modes, {} rotors".format(
            len(torsion_model["low_modes"]),
            len(torsion_model["rotors"])
        ))
        low = torsion_model["low_modes"]
        angular_sd = np.sqrt(np.sum(
            (torsion_model["angle_from_q"] * scales[low]) ** 2, axis=1))
        for rotor, sd in zip(torsion_model["rotors"], angular_sd):
            print("  Bond {}-{}: angular SD {:.1f} degrees".format(
                rotor[0] + 1, rotor[1] + 1, np.degrees(sd)))
        residual_rms = np.sqrt(np.sum(
            (torsion_model["residual_modes"] * scales[low]) ** 2, axis=(1, 2)))
        print("  Largest per-atom residual RMS: {:.3f} Angstrom".format(
            np.max(residual_rms)))
        if np.any(angular_sd > 1.0):
            print("  Broad torsional sampling: local curvature does not determine barriers.")

    # Use joblib to parallelize the geometry generation
    results = Parallel(n_jobs=-1, verbose=show_progress)(
        delayed(sample_single_geometry)(arg) for arg in args
    )

    structures = np.zeros((geom.shape[0], geom.shape[1], num_geoms))
    numbers = np.zeros((num_geoms, len(scales)))

    progress, rejected = 0, 0

    for j, output in enumerate(results):
        if output is None:
            continue
        structures[:, :, j] = output[0]
        numbers[j] = output[1].flatten()
        rejected += output[-1]
        progress += 1

    if show_progress:
        print(f"\nAccepted Geometries: {progress} Rejected Geometries: {rejected}")
        print("Rejection fraction: {:.1%}".format(rejected / (progress + rejected)))
    if rejected > progress:
        warnings.warn("More than half of proposed geometries were rejected; "
                      "the accepted ensemble is strongly conditioned by geometry checks.",
                      RuntimeWarning, stacklevel=2)

    numbers = np.round(numbers, 4)
    if return_metadata:
        return numbers, atomos, structures, freqs, masses
    return numbers, atomos, structures


###############################################################


##MAKES ENSEMBLE###############################################
def make_ensemble(freqlog, num_geoms, temperature, header, bottom):
    try:
        os.mkdir("Geometries")
    except FileExistsError:
        pass
    counter = nemo.tools.start_counter()
    print("\nGenerating geometries...\n")
    numbers, atomos, A, F, M = sample_geometries(
        freqlog, num_geoms, temperature, show_progress=True, return_metadata=True)
    # convert numbers to dataframe
    numbers = pd.DataFrame(
        numbers, columns=[f"mode_{i+1}" for i in range(np.shape(numbers)[1])]
    )
    # check if file exists
    if os.path.isfile(f"Magnitudes_{temperature:.0f}K_.lx"):
        data = pd.read_csv(f"Magnitudes_{temperature:.0f}K_.lx")
        # get only columns with mode_ in the name
        data = data.filter(regex="mode_")
        # remove nan values
        data = data.dropna()
        # join data and numbers on axis 0
        numbers = pd.concat([data, numbers], axis=0, ignore_index=True)
    # concatenate frequencies and masses to numbers
    numbers = pd.concat(
        [pd.DataFrame(F, columns=["freq"]), pd.DataFrame(M, columns=["mass"]), numbers],
        axis=1,
    )
    numbers.to_csv(f"Magnitudes_{temperature:.0f}K_.lx", index=False)
    for n in range(np.shape(A)[2]):
        gfinal = A[:, :, n]
        nemo.tools.write_input(
            atomos,
            gfinal,
            header,
            bottom,
            f"Geometries/Geometry-{n+1+counter}-.com",
        )
    print("\n\nDone! Ready to run.")


################################################################

def check_dielectric(eps,nr):
    if eps < 1 or nr**2 > eps:
        nemo.parser.fatal_error("Dielectric constant must be higher than 1 and the refractive index squared must be lower than the static dielectric constant! Goodbye!")

def load_template(method):
    """Loads the Q-Chem template file."""
    template_dir = os.path.join(os.path.dirname(__file__), "templates")
    template_file = os.path.join(template_dir, f"{method}.in")

    if not os.path.exists(template_file):
        raise FileNotFoundError(f"Template file not found: {template_file}")

    with open(template_file, "r", encoding="utf-8") as f:
        return f.read()

def extract_basic_rem(rem):
    """Extracts relevant information from the rem section and removes $end."""
    return rem.replace("$end", "").strip()

def add_header(rem, num_ex, soc, static, refrac, cm):
    """
    Generates a Q-Chem input header by reading a template file and substituting placeholders.

    Parameters:
    rem (str): The $rem section from the Q-Chem input.
    num_ex (int): Number of excited states.
    static (float): Solvent's static dielectric constant.
    refrac (float): Solvent's refractive index.
    cm (str, optional): Charge and multiplicity information. Defaults to "{cm}".
    geometry (str, optional): Molecular geometry. Defaults to "{geometry}".

    Returns:
    str: The formatted Q-Chem input header.
    """

    def load_template(method):
        """Loads the Q-Chem template file."""
        template_dir = os.path.join(os.path.dirname(__file__), "templates")
        template_file = os.path.join(template_dir, f"{method}.in")

        if not os.path.exists(template_file):
            raise FileNotFoundError(f"Template file not found: {template_file}")

        with open(template_file, "r", encoding="utf-8") as f:
            return f.read()

    def extract_basic_rem(rem):
        """Extracts relevant information from the rem section and removes $end."""
        return rem.replace("$end", "").strip()

    rem = rem.lower().strip()
    method = rem.split()
    try:
        method = method[method.index('method')+1]
    except ValueError:
        method = 'td-dft'

    # Extract relevant part of rem
    basic_rem = extract_basic_rem(rem)

    
    if method == 'eom-ccsd':    
        template = load_template('eom-ccsd')
        header = template.format(
            num_ex=num_ex,
            stat=static,
            optic=refrac**2,
            basic=basic_rem,
            cm=cm,
            soc=soc
        )
    else:
        template = load_template('td-dft')
        header = template.format(
            num_ex=num_ex,
            stat=static,
            optic=refrac**2,
            basic=basic_rem,
            cm=cm,
            soc=soc
        )
    return header

def single_molecule_ensemble(atomos, geom, header, bottom):
    try:
        os.mkdir("Geometries")
    except FileExistsError:
        pass
    nemo.tools.write_input(
        atomos,
        geom,
        header,
        bottom,
        f"Geometries/Geometry-1-.com",
    )
    print("\n\nOptimized molecule calculation created in the Geometries folder.")
    print("\n\nDone! Ready to run.")


def setup_ensemble():
    freqlog = fetch_file("frequency", [".out", ".log"])
    print(f"\n\nFrequency log file: {freqlog}")
    nemo.parser.double_check(freqlog)
    template = fetch_file("QChem template", [".in"])
    charge_multiplicity = nemo.parser.get_cm(freqlog)
    rem, _, extra = nemo.parser.busca_input(template)
    geom, atomos = nemo.parser.pega_geom(freqlog)
    print(f"QChem template file: {template}")
    print("\nThe configurations to be used are:\n")
    rem += extra + "\n"
    print(rem)
    static = input("Solvent's static dielectric constant?\n")
    refrac = input("Solvent's refractive index?\n")
    try:
        static = float(static)
        refrac = float(refrac)
    except ValueError:
        nemo.parser.fatal_error(
            "Dielectric constant and refractive index must be numbers!"
        )
    check_dielectric(static,refrac)
    num_ex = input("How many excited states?\n")
    try:
        num_ex = int(num_ex)
    except ValueError:
        nemo.parser.fatal_error("This must be a number! Better luck next time!")
    abs_only = input("Are you interested in absorption/fluorescence spectra ONLY? (y or n)\n")
    if abs_only.lower() == "y":
        print(
            ("Ok, calculations will only be suitable for absorption "
             "or fluorescence spectrum simulations!\n")
        )
        header = add_header(rem, num_ex, 'false', static, refrac, charge_multiplicity) 
    else:
        print(
            "Ok, calculations will be suitable for all spectra and ISC rate estimates!\n"
        )
        header = add_header(rem, num_ex, 'true', static, refrac, charge_multiplicity)
    header = header.split("#GGG#")
    bottom = header[1]
    header = header[0]
    
    num_geoms = int(input("How many geometries to be sampled?\n"))
    if num_geoms == 0:
        single_molecule_ensemble(atomos, geom, header, bottom)
    else:
        temperature = float(input("Temperature in Kelvin?\n"))
        if temperature < 0:
            nemo.parser.fatal_error("Have you heard about absolute zero? Goodbye!")
        make_ensemble(freqlog, num_geoms, temperature, header, bottom)
        

##NORMALIZED GAUSSIAN##########################################
def gauss(x_value, mean, std):
    y_value = (1 / (np.sqrt(2 * np.pi) * std)) * np.exp(-0.5 * ((x_value - mean) / std) ** 2)
    return y_value


###############################################################


##COMPUTES AVG TRANSITION DIPOLE MOMENT########################
def calc_tdm(osc, delta_e, pesos):
    # Energy terms converted to J
    term = E_CHARGE * (HBAR_J**2) / delta_e
    dipoles = np.sqrt(3 * term * osc / (2 * MASS_E))
    # Conversion in au
    dipoles *= 1.179474389e29
    return np.average(dipoles, weights=pesos) if np.any(pesos) else 0.0


###############################################################


##PREVENTS OVERWRITING#########################################
def naming(arquivo):
    new_arquivo = arquivo
    if arquivo in os.listdir("."):
        duplo = True
        vers = 2
        while duplo:
            new_arquivo = str(vers) + arquivo
            if new_arquivo in os.listdir("."):
                vers += 1
            else:
                duplo = False
    return new_arquivo


###############################################################


##CASK FOR THE RELEVANT STATE##################################
def ask_states(frase):
    estados = input(frase)
    try:
        int(estados[1:])
    except ValueError:
        nemo.parser.fatal_error("It must be S or T and an integer! Goodbye!")
    if estados[0].upper() != "S" and estados[0].upper() != "T":
        nemo.parser.fatal_error("It must be S or T and an integer! Goodbye!")
    return estados.upper()


###############################################################


def get_alpha(eps):
    return max((eps - 1) / (eps + 1),1e-10)


##FETCHES  FILES###############################################
def fetch_file(frase, ends):
    for file in [i for i in os.listdir(".")]:
        for end in ends:
            if end in file:
                return file
    nemo.parser.fatal_error(f"No {frase} file found. Goodbye!")
###############################################################


##RUNS TASK MANAGER############################################
def batch():
    script = fetch_file("batch.sh", ["batch.sh"])
    limite = input("Maximum number of jobs to be submitted simultaneously?\n")
    nproc = input("Number of threads for each individual calculation?\n")
    num = input("Number of calculations in each job?\n")
    try:
        if min(int(limite), int(nproc), int(num)) < 1:
            raise ValueError
    except ValueError:
        nemo.parser.fatal_error("All batch settings must be positive integers. Goodbye!")

    from nemo import slurm_batch

    if slurm_batch.enabled(script):
        nproc, num, limite = map(str, map(int, (nproc, num, limite)))
        with open("nemo-slurm.log", "a", encoding="utf-8") as log:
            Popen(
                ["nemo_batch_run", script, nproc, num, "--slurm-limit", limite],
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        print("Slurm watcher starting. Check nemo-slurm.log for status.")
    elif os.path.exists(os.path.join("Geometries", slurm_batch.STATE)):
        nemo.parser.fatal_error("Restore the Slurm marker in batch.sh before resuming.")
    else:
        with open("limit.lx", "w", encoding="utf-8") as limit_file:
            limit_file.write(str(int(limite)))
        Popen(["nohup", "nemo_batch_run", script, nproc, num])


###############################################################


##FINDS SUITABLE VALUE FOR STD#################################
def detect_sigma():
    try:
        files = [i for i in os.listdir(".") if "Magnitudes" in i and ".lx" in i]
        file = files[0]
        temp = float(file.split("_")[1].strip("K"))
        sigma = np.round(BOLTZ_EV * temp, 3)
    except IndexError:
        print(
            "WARNING: Magnitudes.lx file is absent! Temperature is being set to 300 K!"
        )
        sigma = 0.026
    return sigma


###############################################################

def fetch_nr(file):
    refractive_index = None
    epsilon = None
    with open(file, "r", encoding="utf-8") as f:
        for line in f:
            if "opticaldielectric" in line.lower():
                refractive_index = np.sqrt(float(line.split()[1]))
            elif "dielectric" in line.lower() and "optical" not in line.lower():
                epsilon = float(line.split()[1])
            if refractive_index is not None and epsilon is not None:
                return epsilon, refractive_index
    return epsilon, refractive_index        

def susceptibility_check(
    file,
    fit=None,
    tuning=0,
    chemical_accuracy=0.043,
    *,
    correction=None,
):
    """Report susceptibilities and optionally compare singlets with a fit.

    ``tuning=1`` is silent and returns ``(Mahalanobis distance, root)`` so
    empirical tuning can optimize the selected excited state. The fit ``.npy``
    dictionary must contain ``E_vac``, ``chi`` and ``covariance_matrix``; the
    covariance ordering is ``(chi, E_vac)``.
    All modes use the same state and correction selection. With a fit, both
    correction modes are compared by default. The score adds uncertainties of
    ``chemical_accuracy`` in chi and 0.150 eV in E_vac. Tuning modes affect only
    reporting and the return value.
    """
    C = 0.3243
    if tuning not in (0, 1, 2):
        raise ValueError("tuning must be 0, 1, or 2.")
    if chemical_accuracy < 0.0:
        raise ValueError("chemical_accuracy must be non-negative.")
    if correction is not None and correction not in nemo.parser.PCM_CORRECTIONS:
        raise ValueError("PCM correction must be 'both' or 'ss'.")

    mode = correction or "both"
    *parsed, matching = nemo.parser.pega_energias(file, return_matching=True)
    (
        s_vac,
        t_vac,
        _,
        ss_s,
        ss_t,
        ss_g,
        y_s,
        y_t,
    ) = parsed
    if mode == "ss":
        ss_s, ss_t = (matching[spin]["ptss"] for spin in ("s", "t"))

    eps, nr = fetch_nr(file)
    if eps is None or nr is None:
        raise ValueError(
            f"Could not find both Dielectric and OpticalDielectric in {file}."
        )
    alpha_opt = (nr**2 - 1) / (nr**2 + 1)
    alpha_st = (eps - 1) / (eps + 1)
    if np.isclose(alpha_opt, 0.0) or np.isclose(alpha_st, 0.0):
        raise ValueError(
            "Dielectric and OpticalDielectric must describe a non-vacuum medium."
        )

    chi_s = np.asarray(ss_s, dtype=float) / alpha_opt
    chi_t = np.asarray(ss_t, dtype=float) / alpha_opt
    y_g = float(ss_g) / alpha_st
    y_s = np.asarray(y_s, dtype=float) / alpha_st
    y_t = np.asarray(y_t, dtype=float) / alpha_st

    if tuning != 1:
        if fit is not None or mode == "ss":
            print(f"PCM correction for state table: {mode}")
        print(
            f"{'State':<6} {'E_vac(eV)':<12} "
            f"{'χ(eV)':<10} {'γ(eV)':<10} {'MatchScore':<10}"
        )
        print(f"{'S0':<6} {0.0:<12.3f} {0.0:<10.3f} {y_g:<10.3f} {'-':<10}")
        for i, (energy, chi, gamma) in enumerate(
            zip(s_vac, chi_s, y_s), start=1
        ):
            score = matching['s']['assignment_scores'][i-1]
            print(f"{f'S{i}':<6} {energy:<12.3f} {chi:<10.3f} {gamma:<10.3f} "
                  f"{score:<10.4f}")
        for i, (energy, chi, gamma) in enumerate(
            zip(t_vac, chi_t, y_t), start=1
        ):
            score = matching['t']['assignment_scores'][i-1]
            print(f"{f'T{i}':<6} {energy:<12.3f} {chi:<10.3f} {gamma:<10.3f} "
                  f"{score:<10.4f}")

    if fit is None:
        if tuning == 1:
            raise ValueError("A fit file is required when tuning=1.")
        return None

    try:
        data = np.load(fit, allow_pickle=True).item()
    except (OSError, ValueError, AttributeError) as error:
        raise ValueError(f"Could not load fit data from {fit}.") from error
    try:
        E_vac_fit = float(data["E_vac"])
        chi_fit = float(data["chi"])
        cov_matrix = np.asarray(data["covariance_matrix"], dtype=float)
    except (KeyError, TypeError) as error:
        raise ValueError(
            "The fit file must contain E_vac, chi, and covariance_matrix."
        ) from error

    if cov_matrix.shape != (2, 2):
        raise ValueError(
            "covariance_matrix must have shape (2, 2), ordered as (chi, E_vac)."
        )
    if not np.all(np.isfinite(cov_matrix)):
        raise ValueError("covariance_matrix must contain only finite values.")
    if not np.allclose(cov_matrix, cov_matrix.T, rtol=1.0e-8, atol=1.0e-12):
        raise ValueError("covariance_matrix must be symmetric.")
    try:
        np.linalg.cholesky(cov_matrix)
    except np.linalg.LinAlgError as error:
        raise ValueError("covariance_matrix must be positive definite.") from error

    energy_uncertainty = 0.150
    effective_cov = cov_matrix + np.diag([chemical_accuracy**2, energy_uncertainty**2])
    sigma_chi = np.sqrt(cov_matrix[0, 0])
    sigma_E = np.sqrt(cov_matrix[1, 1])
    correlation = cov_matrix[0, 1] / (sigma_chi * sigma_E)
    effective_correlation = effective_cov[0, 1] / np.sqrt(
        effective_cov[0, 0] * effective_cov[1, 1]
    )

    susceptibilities = {mode: chi_s}
    if correction is None:
        susceptibilities["ss"] = matching["s"]["ptss"] / alpha_opt

    diagnostics = []
    for candidate_mode, chis in susceptibilities.items():
        for root, (energy, chi, gamma) in enumerate(zip(s_vac, chis, y_s), start=1):
            delta_gamma = gamma - y_g
            E_pred = energy - 0.5 * delta_gamma * C
            chi_pred = chi + 0.5 * delta_gamma
            dE = E_vac_fit - E_pred
            dchi = chi_fit - chi_pred
            residual = np.array([dchi, dE], dtype=float)
            distance_squared = float(residual @ np.linalg.solve(effective_cov, residual))
            diagnostics.append({
                "root": root,
                "state": f"S{root}",
                "correction": candidate_mode,
                "E_pred": E_pred,
                "chi_pred": chi_pred,
                "delta_gamma": delta_gamma,
                "dE": dE,
                "dchi": dchi,
                "distance": np.sqrt(max(distance_squared, 0.0)),
            })
    if not diagnostics:
        raise ValueError(f"No singlet excited states were parsed from {file}.")

    # The stable sort favors both, then the lower root, at an exact distance tie.
    diagnostics.sort(key=lambda row: row["distance"])
    numerical_best = diagnostics[0]
    minimum_distance_squared = numerical_best["distance"] ** 2
    for row in diagnostics:
        row["delta_j2"] = max(
            row["distance"] ** 2 - minimum_distance_squared, 0.0
        )
    errors = np.abs([(row["dE"], row["dchi"]) for row in diagnostics])
    dominates = (errors[:, None] <= errors).all(axis=2) & (
        errors[:, None] < errors
    ).any(axis=2)
    frontier = ~dominates.any(axis=0)
    selected = diagnostics[np.flatnonzero(frontier)[0]]

    if tuning == 1:
        return selected["distance"], selected["root"]

    print("\nExperimental Fit\n----------------")
    print(f"E_vac: {E_vac_fit:.3f} ± {sigma_E:.3f} eV")
    print(f"χ:     {chi_fit:.3f} ± {sigma_chi:.3f} eV")
    print(f"Experimental correlation: {correlation:.3f}")
    print(f"Computational uncertainty: χ = {chemical_accuracy:.3f} eV, "
          f"E_vac = {energy_uncertainty:.3f} eV")
    print(f"Effective correlation: {effective_correlation:.3f}")
    print("\nExperimental Comparison\n-----------------------")
    print(
        f"{'State':<6} {'E_pred':<10} {'χ_pred':<10} {'Δγ':<10} "
        f"{'dE':<10} {'dχ':<10} {'M-dist':<10} {'ΔJ²':<10} "
        f"{'Correction':<12} Pareto"
    )
    for i, row in enumerate(diagnostics):
        print(
            f"{row['state']:<6} {row['E_pred']:<10.3f} "
            f"{row['chi_pred']:<10.3f} {row['delta_gamma']:<10.3f} "
            f"{row['dE']:<10.3f} {row['dchi']:<10.3f} "
            f"{row['distance']:<10.3f} {row['delta_j2']:<10.3f}"
            f"{row['correction']:<12}{'yes' if frontier[i] else 'no'}"
        )
    print("\nDistance Evaluation\n-------------------")
    print(
        f"Numerical best match: {numerical_best['state']} "
        f"[{numerical_best['correction']}] "
        f"(Mahalanobis distance = {numerical_best['distance']:.3f})"
    )
    print(f"Selected state: {selected['state']}")
    print(f"Selected correction: --correction {selected['correction']}")
    confidence_limit = np.sqrt(2.30)
    relation = "within" if selected["distance"] <= confidence_limit else "outside"
    print(
        f"The selected state lies {relation} the joint 68% combined "
        "uncertainty region."
    )
    if tuning == 2:
        print("This is the final distance evaluation after the ω-tuning procedure.")
    return None


##FETCHES REFRACTIVE INDEX#####################################
def get_nr():
    coms = [
        file
        for file in os.listdir("Geometries")
        if "Geometr" in file and ".com" in file
    ]
    epsilon, refractive_index = fetch_nr('Geometries/'+coms[0])
    if epsilon is None:
        return 1, 1
    else:
        return epsilon, refractive_index


###############################################################


##QUERY FUNCTION###############################################
def default(default_value, frase):
    new_value = input(frase)
    if new_value == "":
        return default_value
    else:
        return new_value


###############################################################


##STOP SUBMISSION OF JOBS######################################
def abort_batch():
    choice = input(
        "Are you sure you want to prevent new jobs from being submitted? y or n?\n"
    )
    if choice == "y":
        try:
            os.remove("limit.lx")
            print("Done!")
        except FileNotFoundError:
            print("Could not find the files. Maybe you are in the wrong folder.")
    else:
        print("OK, nevermind")


###############################################################


class Watcher:
    def __init__(self, folder, key="Geometr"):
        self.folder = folder
        self.key = key
        self.files = [i[:-4] for i in os.listdir(folder) if i.endswith('.com') and key in i]
        try:
            self.files = sorted(self.files, key=lambda pair: float(pair.split("-")[1]))
        except (ValueError, IndexError):
            pass
        self.number_inputs = len(self.files)
        self.done = []
        self.license_error = []
        self.error = []
        self.running = []
        self.running_batches = 0

    def check(self):
        list_to_check = self.files.copy()
        for input_file in list_to_check:
            input_file_path = f"{self.folder}/{input_file}"

            try:
                # Count "@@@" present in the input file
                with open(f"{input_file_path}.com", "r", encoding="utf-8") as inp_file:
                    num_triple_at = sum(line.count("@@@") for line in inp_file)

                # Now check the corresponding log file
                log_file_path = f"{input_file_path}.log"
                with open(log_file_path, "r", encoding="utf-8") as log_file:
                    have_a_nice_day_count = 0

                    for line in log_file:
                        if "Have a nice day" in line:
                            have_a_nice_day_count += 1
                            if have_a_nice_day_count == num_triple_at +1:#not has_triple_at and have_a_nice_day_count == 1:
                                self.done.append(input_file)
                                self.files.remove(input_file)
                                break
                            #elif has_triple_at and have_a_nice_day_count == 2:
                            #    self.done.append(input_file)
                            #    self.files.remove(input_file)
                            #    break
                        elif "fatal error" in line or "Q-Chem error" in line:
                            self.error.append(input_file)
                            self.files.remove(input_file)
                            break
                        elif "failed standard" in line:
                            self.license_error.append(input_file)
                            self.files.remove(input_file)
                            break

            except FileNotFoundError:
                pass


    def report(self):
        self.check()
        print('\n\n')
        print(f'There are {len(self.done)} successfully completed calculations out of {self.number_inputs} inputs.')
        print(f'{100 * len(self.done) / self.number_inputs:.1f}% of the calculations have been run.')
        if len(self.error) > 0:
            print(f"There are {len(self.error)} failed jobs.")
            print('These are: ', self.error)
        if len(self.license_error) > 0:
            print(f"There are {len(self.license_error)} failed jobs due to license error.")
            print('These are: ', self.license_error)

    def limit(self):
        limit_file = "../limit.lx" if self.key == "Geometr" else "limit.lx"
        try:
            return np.loadtxt(limit_file, encoding='utf-8')
        except (OSError, FileNotFoundError):
            print("limit.lx file removed. Stopping Python process.")
            raise SystemExit(0)

    def _ensure_limit_file(self):
        # Force a limit.lx check even in loops that do not call keep_going.
        self.limit()

    def keep_going(self,num):
        if len(self.running) / num < self.limit():
            return False
        return True

    def clean_failed(self):
        for failed in self.error + self.license_error:
            os.remove(self.folder + "/" + failed + ".log")
        self.files += self.error + self.license_error
        self.error = []
        self.license_error = []

    def run(self, batch_file, nproc, num):
        total_threads = int(nproc) * int(num)
        self.check()
        self.clean_failed()
        inputs = self.files.copy()
        while len(inputs) > 0:
            self._ensure_limit_file()
            next_inputs = inputs[:int(num)]
            num_proc = int(total_threads / len(next_inputs))
            command = ''
            for input_file in next_inputs:
                command += f"qchem -nt {num_proc} {input_file}.com {input_file}.log &\n"
                command += 'sleep 5\n'
                self.running.append(input_file)
                inputs.remove(input_file)
            command += "wait"
            with open(f"cmd_{self.running_batches}_.sh", "w",encoding='utf-8') as cmd:
                cmd.write(command)
            sub = subprocess.call(["bash", batch_file, f"cmd_{self.running_batches}_.sh"])
            self.running_batches += 1
            keep = self.keep_going(num)
            while keep:
                time.sleep(20)
                self.check()
                concluded = self.done + self.error + self.license_error
                self.running = [elem for elem in self.running if elem not in concluded]
                keep = self.keep_going(num)

    def hold_watch(self):
        while len(self.files) > 0:
            self._ensure_limit_file()
            time.sleep(20)
            self.check()

##CHECKS PROGRESS##############################################
def andamento():
    the_watcher = Watcher('Geometries')
    the_watcher.report()

###############################################################

def check_for_updates(package_name):
    try:
        # Get the currently installed version
        installed_version = version(package_name)

        # Fetch the latest version from PyPI
        response = requests.get(f'https://pypi.org/pypi/{package_name}/json')
        response.raise_for_status()
        latest_version = response.json()['info']['version']

        # Compare versions
        if installed_version != latest_version:
            print(f"ATTENTION: Update available! {package_name} {installed_version} -> {latest_version}")
            print("Run `pip install --upgrade {}` to update.".format(package_name))

    except Exception as e:
        print(f"An error occurred while checking for updates: {e}")
        
##RUNS W TUNING################################################
def tuning():
    geomlog = fetch_file("input or log", [".in"])
    omega1 = "0.15"
    passo = "0.02"
    relax = 'yes'
    print(f"Initial Omega: {omega1} bohr^-1")
    print(f"Step: {passo} bohr^-1")
    print(f'Optimize at each step? {relax}')
    change = input("Are you satisfied with these parameters? y or n?\n")
    if change == "n":
        omega1 = default(
            omega1,
            f"Initial omega is {omega1} bohr^-1. If ok, Enter. Otherwise, type it.\n",
        )
        passo = default(
            passo,
            f"Initial step is {passo} bohr^-1. If ok, Enter. Otherwise, type it.\n",
        )
        relax = default(
            relax,
            f"Optimize at each step? {relax}. If ok, Enter. Otherwise, type n.\n",
        )
    script = fetch_file("batch script", ["batch.sh"])
    nproc = input("Number of threads for each calculation\n")
    parallel = input("Minimize submission of jobs: y/n\n")
    with open("limit.lx", "w",encoding="utf-8") as f:
        f.write("10")
    subprocess.Popen(
        [
            "nohup",
            "nemo_tuning",
            geomlog,
            nproc,
            omega1,
            passo,
            relax,
            script,
            parallel,
            "&",
        ]
    )

###############################################################

##RUNS EMPIRICAL W TUNING######################################
def empirical_omega():
    geomlog = fetch_file("input", [".in"])
    fit_data = fetch_file("file with spec2epsilon fit data", [".npy"])
    omega1 = "0.15"
    passo = "0.02"
    relax = "yes"
    print(f"Initial Omega: {omega1} bohr^-1")
    print(f"Step: {passo} bohr^-1")
    print(f"Optimize at each step? {relax}")
    change = input("Are you satisfied with these parameters? y or n?\n")
    if change.lower() == "n":
        omega1 = default(
            omega1,
            f"Initial omega is {omega1} bohr^-1. If ok, Enter. Otherwise, type it.\n",
        )
        passo = default(
            passo,
            f"Initial step is {passo} bohr^-1. If ok, Enter. Otherwise, type it.\n",
        )
        relax = default(
            relax,
            f"Optimize at each step? {relax}. If ok, Enter. Otherwise, type n.\n",
        )
    script = fetch_file("batch script", ["batch.sh"])
    nproc = input("Number of threads for each calculation\n")

    with open("limit.lx", "w", encoding="utf-8") as f:
        f.write("10")
    subprocess.Popen(
        [
            "empirical_tuning",
            geomlog,
            nproc,
            omega1,
            passo,
            relax,
            script,
            fit_data,
        ],
        start_new_session=True,
    )

###############################################################

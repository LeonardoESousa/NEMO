"""Normal coordinates and electronic references for option 10."""
from dataclasses import dataclass
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import warnings

import numpy as np
from scipy.constants import physical_constants, c, h, electron_volt
from . import tools
from .vibronic import BOHR, SCALE, centred, rotation

HA = physical_constants["Hartree energy in eV"][0]
CM = h*c*100/electron_volt
ELEMENTS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
            "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
            "I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir "
            "Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No "
            "Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split()


@dataclass
class Minimum:
    atoms: list
    xyz: np.ndarray
    mass: np.ndarray
    energy: np.ndarray
    modes: np.ndarray


def _basis(xyz, mass):
    rigid = tools._rigid_basis(xyz, mass)
    return np.linalg.qr(rigid, mode='complete')[0][:, rigid.shape[1]:]


def _checkpoint(text):
    def array(key):
        match = re.search(r"^" + key + r"\s+[IR]\s+N=\s*(\d+)\s*$", text, re.M)
        if not match:
            raise ValueError(f"Missing {key} in formatted frequency checkpoint")
        fields = text[match.end():].split(None, int(match[1]))[:int(match[1])]
        return np.array([float(x.replace("D", "E")) for x in fields])

    atoms = [ELEMENTS[int(i)] for i in array("Atomic numbers")]
    xyz = array("Current cartesian coordinates").reshape(-1, 3)*BOHR*1e10
    mass = array("Real atomic weights")
    return _hessian(atoms, xyz, mass, array("Cartesian Force Constants"))


def _hessian(atoms, xyz, mass, packed):
    root = np.repeat(np.sqrt(mass), 3)
    force = np.zeros((len(root), len(root)))
    force[np.tril_indices(len(root))] = packed
    force += np.tril(force, -1).T
    force *= HA / (BOHR*1e10)**2 / np.outer(root, root)
    q = _basis(xyz, mass)
    eig, modes = np.linalg.eigh(q.T @ force @ q)
    return Minimum(atoms, xyz, mass, np.sign(eig)*np.sqrt(abs(eig))/SCALE, q @ modes)


def orientation(text, gaussian=False):
    key = (r"(?:Standard|Input|Z-Matrix) orientation:" if gaussian else
           r"Standard Nuclear Orientation\s*\(Angstroms\)")
    parts = re.split(key, text, flags=re.I)
    if len(parts) < 2:
        raise ValueError("Missing Cartesian orientation in Angstroms")
    atoms, xyz = [], []
    for line in parts[-1].splitlines():
        fields = line.split()
        if len(fields) == (6 if gaussian else 5) and fields[0].isdigit():
            atoms.append(ELEMENTS[int(fields[1])] if gaussian else fields[1].capitalize())
            xyz.append([float(f) for f in fields[-3:]])
        elif atoms:
            break
    if not atoms:
        raise ValueError("Empty Cartesian orientation")
    return atoms, np.array(xyz)


def _log(path, text):
    gaussian = 'Frequencies --' in text or bool(re.search(r'Frequencies\s+--', text))
    hp = gaussian and 'Coord Atom Element:' in text
    key = r"Frequencies\s+---(?!-)" if hp else (
        r"Frequencies\s+--(?!-)" if gaussian else r"Frequency:")
    blocks = re.split(r"^\s*" + key + r"[ \t]*", text, flags=re.M)
    if len(blocks) == 1:
        raise ValueError(f"{path}: no harmonic frequency blocks")
    atoms, xyz = orientation(blocks[0], gaussian)
    printed = re.findall(r"Has Mass\s+([0-9.]+)", text, re.I) if not gaussian else []
    mass = (np.array(printed[:len(atoms)], float) if len(printed) >= len(atoms)
            else tools._sampling_atomic_masses(atoms, str(path)))
    n = len(atoms)
    freq, modes = [], []
    for block in blocks[1:]:
        lines = block.splitlines()
        f = [float(x) for x in lines[0].split()]
        freq.extend(f)
        header = next((idx for idx, line in enumerate(lines) if
                       ('Coord Atom Element:' in line if hp else re.search(r'\bX\s+Y\s+Z\b', line))), None)
        if header is None:
            raise ValueError(f"{path}: missing displacement vectors")
        rows = lines[header+1:header+1+(3*n if hp else n)]
        a = np.array([row.split()[3 if hp else (2 if gaussian else 1):] for row in rows], float)
        if hp:
            modes.append(a.reshape(3*n, len(f)))
        else:
            modes.append(a.reshape(n, len(f), 3).transpose(0, 2, 1).reshape(3*n, len(f)))
    q = _basis(xyz, mass)
    if len(freq) != q.shape[1]:
        raise ValueError(f"{path}: expected {q.shape[1]} modes, found {len(freq)}")
    if gaussian and "1\\1\\GINC-" in text:
        archive = "".join(text.rsplit("1\\1\\GINC-", 1)[1].split()).split("\\\\")
        if len(archive) > 5 and "NImag=" in archive[4]:
            rows = [row.split(",") for row in archive[3].split("\\")[1:]]
            packed = archive[5].split(",")
            if len(packed) == 3*n*(3*n+1)//2 and [r[0] for r in rows] == atoms:
                # The archive coordinates and force constants share the input
                # frame, which can differ from Gaussian's standard orientation.
                coords = np.array([r[-3:] for r in rows], float)
                m = _hessian(atoms, coords, mass, np.array(packed, float))
                if not np.allclose(m.energy/CM, freq, atol=.5, rtol=2e-5):
                    raise ValueError(f"{path}: archive Hessian disagrees with printed frequencies")
                return m
    a = np.column_stack(modes) * np.repeat(np.sqrt(mass), 3)[:, None]
    a /= np.linalg.norm(a, axis=0)
    u, s, vt = np.linalg.svd(q.T @ a)
    if np.min(s) < .5:
        raise ValueError(f"{path}: inconsistent or imprecise normal modes, use fchk")
    if not hp:
        warnings.warn(f"{path}: rounded modes projected and orthogonalized. Prefer fchk or high precision.")
    return Minimum(atoms, xyz, mass, np.array(freq)*CM, q @ u @ vt)


def read_minimum(path):
    path = Path(path).resolve()
    ext = path.suffix.lower()
    if ext == '.chk':
        if not shutil.which("formchk"):
            raise ValueError("Run Gaussian formchk input.chk output.fchk and supply the .fchk")
        with tempfile.TemporaryDirectory() as work:
            out = Path(work) / 'frequency.fchk'
            subprocess.run(['formchk', str(path), str(out)], check=True)
            return read_minimum(out)
    text = path.read_text()
    m = _checkpoint(text) if ext in ('.fchk', '.fch') else _log(path, text)
    if not len(m.energy) or not np.all(np.isfinite(m.energy) & (m.energy > 0)):
        raise ValueError(f"{path}: positive vibrational frequencies required, check imaginary modes")
    return m


def reference(text):
    """Vacuum or NEMO single-PCM effective reference, in eV."""
    block = text.split('Have a nice day')[0]
    eom = 'Solving for EOMEE-CCSD' in block
    pcm = re.search(r'^\s*solvent_method\s*=?\s*(pcm|smd|cosmo)', block, re.M | re.I)
    if pcm and not eom:
        raise ValueError("First job contains solvent. Supply an independent vacuum reference")
    patterns = ([r'(?:CCSD total energy|Total CCSD energy|CCSD energy)'] if eom else
                ['Total energy in the final basis set', 'Total energy'])
    for pattern in patterns:
        found = re.search(r'^\s*' + pattern + r'\s*[:=]\s*([-+\d.DEd]+)', block, re.M | re.I)
        if found:
            break
    if not found or (not eom and len(text.split("Have a nice day")) < 3):
        raise ValueError("Missing vacuum reference. Use a vacuum + PCM SP or supply a vacuum total in Hartree")
    total = float(found[1].upper().replace('D', 'E'))
    if pcm:
        # Same zero-field extrapolation as NEMO's single-PCM EOM model.
        # This is an SCF-level estimate of the solvent contribution.
        def energy(label):
            line = re.search(label + r"[^=\n]*=\s*([-+\d.EeDd]+)", block)
            if not line:
                raise ValueError("Missing PCM reference component: " + label)
            return float(line[1].upper().replace("D", "E"))
        total += energy("Solute Internal Energy") - energy("Total Free Energy")
        warnings.warn("EOM single-PCM effective reference: CCSD total plus SCF "
                      "polarization correction. This is not a vacuum calculation.")
    return total*HA


def sp_rotation(text, minimum):
    atoms, x = orientation(text.split('Have a nice day')[0])
    if atoms != minimum.atoms:
        raise ValueError("SP and frequency atom order differ")
    x, y = centred(x, minimum.mass), centred(minimum.xyz, minimum.mass)
    r = rotation(x, y, minimum.mass)
    if np.max(np.linalg.norm(x @ r - y, axis=1)) > .005:
        raise ValueError("SP and frequency coordinates differ by more than 0.005 Angstrom")
    return r


def etf(text, n, root=1):
    """Q-Chem real ETF derivative coupling, in inverse bohr, S0/S1 only."""
    matches = list(re.finditer(r'between states\s+(\d+)\s+and\s+(\d+)', text, re.I))
    for i, match in enumerate(matches):
        if set(match.groups()) != {'0', str(root)}:
            continue
        block = text[match.end():matches[i+1].start() if i+1 < len(matches) else None]
        if 'with ETF' not in block:
            continue
        rows = []
        for line in block.split('with ETF', 1)[1].splitlines():
            parts = line.split()
            if len(parts) == 4 and parts[0] == str(len(rows)+1):
                rows.append([float(s.replace('D', 'E')) for s in parts[1:]])
                if len(rows) == n:
                    return np.array(rows)
            elif rows:
                break
        raise ValueError("Incomplete S0/S1 ETF vector")
    return None

def derivative_from_sp(text, minimum):
    """Match the singlet index and orientation in the actual NAC job."""
    for block in text.split("Have a nice day"):
        if "with ETF" not in block:
            continue
        states = re.findall(r"Excited state\s+(\d+): excitation energy[^\n]*\n"
                            r"(?:[^\n]*\n)?\s*Multiplicity:\s*(Singlet|Triplet)", block, re.I)
        singlets = [int(i) for i, spin in states if spin.lower() == 'singlet']
        if states and not singlets:
            continue
        if not states and not re.search(r'cis_triplets\s+false', block, re.I):
            raise ValueError("Unverified ETF state indices. Supply an explicit S0/S1 vector")
        vector = etf(block, len(minimum.mass), singlets[0] if singlets else 1)
        if vector is not None:
            return vector @ sp_rotation(block, minimum)
    return None

"""Read Q-Chem frequency Hessians, never optimization Hessian estimates."""
import re

import numpy as np
from scipy.constants import physical_constants


def _tensor(block, size):
    """High precision finite-difference tensor, one N × 3 slice per coordinate."""
    slices = re.split(r"Order\s+1,\s*Size\s+" + str(size) + r"\b", block)
    if len(slices) != size + 1:
        return None
    matrix = np.empty((size, size))
    for k, part in enumerate(slices[1:]):
        lines = part.strip().splitlines()
        if not lines or lines[0].split() != ["Atom", "X", "Y", "Z"]:
            return None
        for atom in range(size // 3):
            if atom + 1 >= len(lines):
                return None
            row = lines[atom + 1].split()
            if len(row) != 4 or row[0] != str(atom + 1):
                return None
            matrix[k, 3*atom:3*atom+3] = row[1:]
    return matrix


def _blocks(block, size):
    """Q-Chem numbered column blocks, in Cartesian component order."""
    matrix = np.empty((size, size))
    start = 0
    triangular = False
    lines = iter(line.split() for line in block.splitlines() if line.strip())
    for header in lines:
        if header[0] != str(start + 1):
            if start == 0 and not header[0].isdigit():
                continue
            return None
        end = start + len(header)
        if end > size or header != [str(j+1) for j in range(start, end)]:
            return None
        for i in range(start if triangular else 0, size):
            row = next(lines, [])
            if i == 0 and start == 0 and len(header) > 1:
                triangular = len(row) == 2
            stop = min(end, i+1) if triangular else end
            if len(row) != stop - start + 1 or row[0] != str(i+1):
                return None
            matrix[i, start:stop] = row[1:]
        if end == size:
            if triangular:
                matrix = np.tril(matrix) + np.tril(matrix, -1).T
            return matrix
        start = end
    return None


def read_force(text, masses):
    """Return a Cartesian Hessian (Hartree/bohr²), mass convention and source."""
    # Do not pick up a Hessian belonging to a preceding job in a batch.
    job = re.split(r"(?im)^\s*Running Job \d+ of \d+.*$", text)[-1]
    size = 3 * len(masses)
    tensors = list(re.finditer(
        rf"FINAL TENSOR RESULT:\s*Order 2,\s*Size {size}\b", job, re.I))
    if tensors:
        block = job[tensors[-1].end():].split("Finishing finite difference")[0]
        matrix = _tensor(block.replace("D-", "E-").replace("D+", "E+"), size)
        if matrix is not None:
            return matrix, False, "finite-difference tensor"

    headers = list(re.finditer(
        r"(?im)^[ \t]*(?:Final Hessian|Cartesian Hessian|Hessian of the \w+ Energy"
        r"|(?:Projected[ -]+)?Mass[ -]*Weighted Hessian)(?: Matrix)?[^\n]*$", job))
    for i, header in enumerate(headers):
        end = headers[i+1].start() if i+1 < len(headers) else len(job)
        block = job[header.end():end].replace("D-", "E-").replace("D+", "E+")
        matrix = _blocks(block, size)
        if matrix is not None:
            weighted = "mass" in header[0].lower()
            if weighted:
                roots = np.repeat(np.sqrt(masses), 3)
                matrix *= np.outer(roots, roots)
            return matrix, weighted, header[0].strip()
    if tensors or headers:
        raise ValueError("Incomplete or unsupported Q-Chem Hessian matrix")
    return None


def mass_scales():
    """Possible mass units in a printed mass-weighted Hessian."""
    return (1., physical_constants["atomic mass constant"][0] /
            physical_constants["electron mass"][0])

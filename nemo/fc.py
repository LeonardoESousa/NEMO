"""Option 10: generate self-contained FC ensembles at one temperature."""
from pathlib import Path
import re
import warnings
import numpy as np
from . import analysis, fc_fit, fc_rotors, fc_methyl, ht as herzberg, storage, vibronic as vib
from .fc_input import HA, read_minimum, reference, sp_rotation, derivative_from_sp


def endpoint(frame, state):
    row = frame.iloc[0]
    suffix = state.lower()
    return row['gamma_'+suffix] + row.get('chi_'+suffix, 0.)


def _energy(frames, totals, state, geometry):
    """Vacuum electronic energy at a given minimum, excluding ZPE."""
    row = frames[geometry].iloc[0]
    excitation = 0. if state == "S0" else row["e_"+state.lower()]
    return totals[geometry] + excitation


def pair_data(a, b, frames, minima, totals, dt, width):
    """Signed vacuum E00 and difference in equilibrium solvation coefficients."""
    x = frames[a].iloc[0]
    y = frames[b].iloc[0]
    gap = (_energy(frames, totals, b, b) - _energy(frames, totals, a, a)
           + .5*(minima[b].energy.sum()-minima[a].energy.sum()))
    pair = dict(e00=gap, slope=endpoint(frames[b], b)-endpoint(frames[a], a),
                dt=dt, width=width)
    if a == "S0":
        pair["chi"] = y['chi_'+b.lower()]
    else:
        # Both endpoint estimates are evaluated in their own SP frame.
        def relative(row):
            def direction(s):
                return [row.get(f'dmu_{s}_{axis}', np.nan) for axis in 'xyz']
            return float(analysis.pair_reorganization(
                row.chi_s1, row.chi_t1, direction("s1"), direction("t1"), 0., 1.))
        pair["chi"] = (relative(x)+relative(y))/2
        pair["soc2"] = (x.soc_s1_t1**2 + y.soc_t1_s1**2)/2
    if not np.all(np.isfinite(list(pair.values()))) or pair["chi"] < 0:
        raise ValueError(f"Invalid SP parameters for {a}/{b}")
    return pair


def build(inputs, temperature=300., width=.015, dt=.10, correction="both",
          nac="auto", directory=".", prefix="FC", references=None, *, model="zp", ht=False, rotors="harmonic",
          ht_dielec=None):
    """Generate LX files from a mapping of state to (frequency, SP).

    Width is residual sigma in eV and dt is in fs. Model 'zp' fits both SP
    relaxations using zero-point-weighted internal coordinates. Select
    'cartesian' for the original Cartesian harmonic transformation.
    With zp, rotors="coupled" matches thermal rotor variances and
    rotors="methyl" treats methyl groups as independent quantum rotors.
    ht=True adds experimental TDA sum-over-states linear operators.
    TDA phosphorescence uses spin-mixed T1 radiative moments and, with
    ht=True, their analytic response at fixed spin-free energies.
    Supply ht_dielec=(epsilon, n) to build optical HT correlations at a
    specific solvent field. Rebuild that correlation for a different field.
    """
    if model not in ("zp", "cartesian"):
        raise ValueError("Choose zp or cartesian for the FC model")
    if rotors not in ("harmonic", "coupled", "methyl") or (model != "zp" and rotors != "harmonic"):
        raise ValueError("Rotor treatments require zp and harmonic, coupled or methyl")
    if len(inputs) < 2 or not set(inputs) <= {"S0", "S1", "T1"}:
        raise ValueError("Supply at least two of S0, S1 and T1")
    if not all(np.isfinite(v) and v > 0 for v in (temperature, width, dt)):
        raise ValueError("Temperature, linewidth and time step must be positive and finite")
    paths = {s: Path(directory)/f"{prefix}_{s}_.lx" for s in inputs}
    for path in paths.values():
        if path.exists():
            raise FileExistsError(f"{path} exists. Choose a new prefix")
    kbt = analysis.BOLTZ_EV*temperature
    times = np.arange(int(np.ceil(8*vib.HB/(width*dt)))+1)*dt
    minima, frames, totals = {}, {}, {}
    pairs = {s: {} for s in inputs}
    local, methyl, angular = {}, {}, {}
    rotor_bonds = None
    derivative = None
    methods = set()
    settings = {}
    for state, (freq, sp) in inputs.items():
        minimum = read_minimum(freq)
        if rotors != "harmonic":
            if rotors == "coupled":
                minimum, bonds = fc_rotors.coupled(minimum, kbt)
            else:
                reduced, part = fc_methyl.partition(minimum)
                bonds = [] if part is None else part.bonds
                if part is not None:
                    methyl[state] = part
            if rotor_bonds is not None and rotor_bonds != bonds:
                raise ValueError("Inconsistent rotor bonds across minima")
            rotor_bonds = bonds
            print(f"{state} {rotors} rotor count = {len(bonds)}")
        minima[state] = reduced if state in methyl else minimum
        text = Path(sp).read_text()
        r = sp_rotation(text, minimum)
        first = text.split('Have a nice day')[0]
        methods.add(('Solving for EOMEE-CCSD' in first,
                     bool(re.search(r'^\s*solvent_method\s*=?\s*pcm', first, re.I | re.M))))
        for key, value in re.findall(r"^\s*(method|exchange|basis|omega|correlation)\s*=?\s+([^\s!]+)",
                                     text.split("Have a nice day")[0].lower(), re.M):
            if settings.setdefault(key, value) != value:
                raise ValueError(f"Inconsistent SP {key} at {state}")
        totals[state] = (references[state]*HA if references and state in references
                         else reference(text))
        frame = analysis.gather_data(state, save=False, filename=str(Path(sp).resolve()),
                                     correction=correction, kbt=kbt)
        if state != "S0" and "e_"+state.lower() not in frame:
            raise ValueError(f"{state} is missing from {sp}")
        frames[state] = frame
        if ht and (state == "T1" or {"S0", "S1"} <= inputs.keys()):
            options = {}
            if state == "T1" or ht_dielec is not None:
                options["retained"] = tuple(len(frame.filter(regex=f"^e_{spin}[0-9]+$").columns)
                                            for spin in "st")
                if ht_dielec is not None and "S0" in inputs:
                    from . import soc, tools
                    eps, nr = ht_dielec
                    if not eps >= nr**2 >= 1 or nr < 1:
                        raise ValueError("Require epsilon >= n² and n >= 1")
                    field = (tools.get_alpha(eps), tools.get_alpha(nr**2))
                    options["medium_gaps"] = soc.medium(frame.iloc[0], *field, state.lower())[:2]
            local[state] = herzberg.read(text, minimum, state, inputs, **options)
            if state in methyl:
                angular[state] = {key: g @ part.tangent for key, (_, g) in local[state].items()}
                local[state] = {key: (c, g @ part.bath) for key, (c, g) in local[state].items()}
        if state == 'S1' and 'S0' in inputs and nac:
            vector = (derivative_from_sp(text, minimum) if nac == 'auto'
                      else np.loadtxt(nac, ndmin=2) @ r)
            if vector is None:
                print("No S0/S1 ETF derivative coupling found. IC omitted.")
            else:
                if vector.shape != minimum.xyz.shape or not np.isfinite(vector).all():
                    raise ValueError("Expected one finite x y z NAC row per atom in SP orientation")
                derivative = vib.derivative_coefficients(minima[state], vector)
                if state in methyl:
                    v = vib.derivative_coefficients(minimum, vector)/np.sqrt(minimum.energy)
                    angular["ic"] = (v @ part.tangent / (vib.SCALE*part.inertia))[None, :]
    if len(methods) != 1:
        raise ValueError("Use the same SP method for all minima")
    for a, b in [('S0', 'S1'), ('S0', 'T1'), ('S1', 'T1')]:
        if a not in inputs or b not in inputs:
            continue
        base = pair_data(a, b, frames, minima, totals, dt, width)
        if abs(base["e00"]) > np.pi*vib.HB/dt:
            raise ValueError("0-0 energy exceeds Fourier grid. Check references or reduce dt")
        base["model"] = model
        if rotors != "harmonic":
            base.update(rotors=rotors, rotor_count=len(rotor_bonds))
        if model == "zp":
            la = _energy(frames, totals, a, b) - _energy(frames, totals, a, a)
            lb = _energy(frames, totals, b, a) - _energy(frames, totals, b, b)
            try:
                if methyl:
                    j, k, cost, angle = fc_methyl.transform(
                        minima[a], minima[b], methyl[a], methyl[b], la, lb)
                else:
                    j, k, cost = fc_fit.transform(minima[a], minima[b], la, lb)
            except (ValueError, np.linalg.LinAlgError) as exc:
                raise ValueError(f"{a}/{b} FC fit failed: {exc}") from exc
            base["mapping_cost_eV"] = cost
            print(f"{a}/{b} SP relaxations on {a}, {b} = {la:.6f}, {lb:.6f} eV")
            if (a, b) == ("S1", "T1"):
                # Give the residual Gaussian the centroid required by
                # thermal detailed balance, just like the solvent kernel.
                base["balance_shift"] = width**2/(2*kbt)
        else:
            j, k = vib.transform(minima[a], minima[b])
        for i, f in [(a, b), (b, a)]:
            if (i, f) == ('S0', 'T1'):
                continue
            print(f"{i} to {f}: {len(times)} correlation points", flush=True)
            pair = base.copy()
            if i == b:
                pair.update(e00=-base["e00"], slope=-base["slope"])
                j, k = j.T, -j.T @ k
            if model == "zp":
                pair["lambda_initial"], pair["lambda_final"] = (
                    (la, lb) if i == a else (lb, la))
                h, g = minima[i].energy, minima[f].energy
                variance = 1/np.tanh(h/(2*kbt))/h
                curvature = .25*((j**2 @ variance) @ (g**2) - variance @ (h**2))
                pair["curvature_eV"] = curvature
            operators = {}
            if ht:
                operators = herzberg.operators(local, i, f, j, k, minima[i].energy)
                if "ht_mu" in operators and ht_dielec is not None:
                    pair["ht_field"] = np.asarray(field)
                pair["ht_anchor"] = "T1" if "T1" in (i, f) else i
            first = {} if methyl else None
            fc, ic, traces = vib.correlation(
                minima[i].energy, minima[f].energy, j, k, kbt, times,
                derivative if (i, f) == ('S1', 'S0') else None, operators=operators,
                **({"first": first} if methyl else {}))
            pair.update(corr=fc, **traces)
            if ic is not None:
                pair["ic"] = ic
            if methyl:
                reverse = (i, f) == ("S1", "T1")
                grad = {}
                if "ht_mu" in operators:
                    grad["ht_mu"] = angular[i]["mu"]
                if "ht_soc" in operators:
                    soc = angular["T1"]["ground" if f == "S0" else "isc"]
                    grad["ht_soc"] = soc.conj() if reverse else soc
                if ic is not None:
                    grad["ic"] = angular["ic"]
                curvature += fc_methyl.merge(methyl[i], methyl[f], angle if i == a else -angle,
                                              kbt, times, reverse, grad, first, pair)
                pair["curvature_eV"] = curvature
            if model == "zp":
                print(f"{i} to {f} mean curvature contribution = {curvature:.6f} eV")
                if abs(curvature) > max(1e-10, pair["lambda_final"]):
                    warnings.warn(f"{i} to {f}: curvature exceeds SP relaxation. "
                                  "Validate soft modes and electronic state character.")
            for key in ("corr", "ic", *traces):
                if key in pair:
                    vib.density(pair, pair[key], width)
            pairs[i][f] = pair
    for state, path in paths.items():
        storage.write_fc(path, frames[state], pairs[state])
        print(f"Saved {path}")
    return paths


def menu(correction):
    inputs, references = {}, {}
    print("Use matched SP methods and atom ordering. S1 and T1 refer to vacuum root 1.")
    for state in ("S0", "S1", "T1"):
        freq = input(f"{state} frequency (.fchk/.chk or Gaussian/Q-Chem log, blank skips): ").strip()
        if not freq:
            continue
        sp = input(f"{state} NEMO SP log: ").strip()
        inputs[state] = freq, sp
        try:
            print(f"Ground reference (effective for PCM EOM): {reference(Path(sp).read_text())/HA:.10f} Hartree")
        except ValueError as exc:
            print(exc)
            references[state] = float(input("Verified vacuum ground total (CCSD for EOM), Hartree: "))
    nac = None
    if {"S0", "S1"} <= inputs.keys():
        nac = input("IC: S1 SP ETF [auto], vector file in bohr^-1, or none: ").strip() or "auto"
        if nac.lower() == 'none':
            nac = None
    model = input("FC model [zp] (SP-constrained internal coordinates) "
                  "or cartesian, ht (harmonic FC+HT), coupled (coupled FC+HT), "
                  "methyl (independent methyl FC+HT): ").strip().lower() or "zp"
    ht = model in ("ht", "coupled", "methyl")
    rotors = model if model in ("coupled", "methyl") else "harmonic"
    temperature = float(input("Temperature in K [300]: ") or 300)
    width = float(input("Residual Gaussian sigma in eV [0.015]: ") or .015)
    dt = float(input("Time step in fs [0.10]: ") or .10)
    prefix = input("File prefix [FC]: ").strip() or "FC"
    ht_dielec = None
    if ht and "S0" in inputs:
        values = input("HT solvent epsilon and n, space separated [vacuum moments]: ").split()
        if values:
            ht_dielec = tuple(map(float, values))
    return build(inputs, temperature, width, dt, correction, nac, prefix=prefix,
                 references=references, model="zp" if ht else model, ht=ht, rotors=rotors, ht_dielec=ht_dielec)

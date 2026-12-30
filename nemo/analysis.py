#!/usr/bin/env python3
import os
import re
import shutil
import tempfile
import warnings
from contextlib import contextmanager
from functools import partial
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.integrate import trapezoid
import nemo.tools
import nemo.parser
import nemo.soc
import nemo.eom
from nemo import storage, vibronic
from nemo.fc_input import HA

# pylint: disable=unbalanced-tuple-unpacking

LIGHT_SPEED = nemo.parser.LIGHT_SPEED
HBAR_EV = nemo.parser.HBAR_EV
HBAR_J = nemo.parser.HBAR_J
BOLTZ_EV = nemo.parser.BOLTZ_EV
E_CHARGE = nemo.parser.E_CHARGE
MASS_E = nemo.parser.MASS_E
EPSILON_0 = nemo.parser.EPSILON_0


##RETURNS LIST OF LOG FILES WITH NORMAL TERMINATION######################################
def check_normal(folder):
    watcher = nemo.tools.Watcher(folder)
    watcher.check()
    return [i+'.log' for i in watcher.done]    

#########################################################################################


def _geometry_number(file_name, fallback):
    """Extract geometry number from canonical names like Geometry-12-.log."""
    match = re.search(r"-(\d+)-", file_name)
    if match:
        return int(match.group(1))
    return fallback


def _resolve_log_file(filename, source_dir=None):
    """Resolve a user-provided log filename/path and ensure it exists."""
    log_path = filename
    if source_dir and not os.path.isabs(log_path):
        log_path = os.path.join(source_dir, log_path)
    log_path = os.path.abspath(log_path)
    if not os.path.isfile(log_path):
        nemo.parser.fatal_error(f"File {log_path} was not found.")
    return log_path


def _detect_single_file_setup(file_name):
    """Detect calculation type and number of states from a single log file."""
    file_path = os.path.join("Geometries", file_name)
    for calculation_type, parser_fn in (
        ("tddft", nemo.parser.pega_energias),
        ("eom-ccsd", nemo.eom.pega_energias),
    ):
        try:
            singlets, triplets, oscs, ss_s, ss_t, _, y_s, y_t = parser_fn(file_path)
            n_state = len(singlets)
            if n_state <= 0:
                continue
            return n_state, calculation_type
        except (IndexError, ValueError, TypeError, FileNotFoundError):
            continue
    nemo.parser.fatal_error(
        f"Could not detect excited-state setup from Geometries/{file_name}."
    )


@contextmanager
def _temporary_geometry_workspace(log_path, staged_name="Geometry-1-.log"):
    """Create a temporary workspace that mimics the legacy Geometries layout."""
    with tempfile.TemporaryDirectory() as temp_dir:
        geom_dir = os.path.join(temp_dir, "Geometries")
        os.mkdir(geom_dir)
        staged_log = os.path.join(geom_dir, staged_name)
        shutil.copy2(log_path, staged_log)
        previous = os.getcwd()
        os.chdir(temp_dir)
        try:
            yield os.path.basename(staged_log)
        finally:
            os.chdir(previous)


#########################################################################################


##READS NUMBER OF EXCITED STATES FROM INPUT FILE#########################################
def read_cis(file):
    file = file[:-3] + "com"
    text = open("Geometries/" + file, "r", encoding="utf-8").read().lower()
    if "cis_n_roots" in text:
        n_state = int(text.split("cis_n_roots")[1].split()[0])
        calculation_type = "tddft"
    elif "ee_singlets" in text:
        n_state = int(text.split("ee_singlets")[1].split()[0])
        calculation_type = "eom-ccsd"
    return n_state, calculation_type


#########################################################################################


def get_osc_phosph(files, singlets, triplets, n_state, phosph_osc):
    # removed correction from phosph_osc calculation
    eng_singlets = singlets  # - (alphast2/alphaopt1)*Ss_s
    eng_triplets = triplets  # - (alphast2/alphaopt1)*Ss_t
    for j in range(singlets.shape[0]):
        tos = phosph_osc(
            files[j],
            min(n_state, eng_triplets.shape[1]),
            eng_singlets[j, :],
            eng_triplets[j, :],
        )
        try:
            osc_strengths = np.vstack((osc_strengths, tos))
        except NameError:
            osc_strengths = tos
    return osc_strengths


##GETS ALL RELEVANT INFORMATION FROM LOG FILES###########################################
def analysis(files, n_state, get_energies, dipole_rows=None):
    numbers = []
    for idx, file in enumerate(files, start=1):
        parsed = get_energies("Geometries/" + file)
        if dipole_rows is not None:
            dipole_rows.append(tuple(v[:n_state] for v in parsed[8:10]))
        (
            singlets,
            triplets,
            oscs,
            ss_s,
            ss_t,
            ground_pol,
            y_s,
            y_t,
        ) = parsed[:8]
        singlets = np.array([singlets[:n_state]])
        triplets = np.array([triplets[:n_state]])
        oscs = np.array([oscs[:n_state]])
        ss_s = np.array([ss_s[:n_state]])
        ss_t = np.array([ss_t[:n_state]])
        y_s = np.array([y_s[:n_state]])
        y_t = np.array([y_t[:n_state]])
        ground_pol = np.array([ground_pol])
        try:
            total_singlets = np.vstack((total_singlets, singlets))
            total_triplets = np.vstack((total_triplets, triplets))
            total_oscs = np.vstack((total_oscs, oscs))
            total_ss_s = np.vstack((total_ss_s, ss_s))
            total_ss_t = np.vstack((total_ss_t, ss_t))
            total_y_s = np.vstack((total_y_s, y_s))
            total_y_t = np.vstack((total_y_t, y_t))
            total_ground_pol = np.append(total_ground_pol, ground_pol)
        except NameError:
            total_singlets = singlets
            total_triplets = triplets
            total_oscs = oscs
            total_ss_s = ss_s
            total_ss_t = ss_t
            total_y_s = y_s
            total_y_t = y_t
            total_ground_pol = ground_pol
        numbers.append(_geometry_number(file, idx))
    numbers = np.array(numbers)[:, np.newaxis]
    return (
        numbers,
        total_singlets,
        total_triplets,
        total_oscs,
        total_ss_s,
        total_ss_t,
        total_ground_pol,
        total_y_s,
        total_y_t,
    )


#########################################################################################


##PRINTS EMISSION SPECTRUM###############################################################
def printa_espectro_emi(initial, eps, refractive_index, emission):
    mean_rate, error_rate = emission.rate, emission.error
    energy = emission["Energy"].to_numpy()
    mean_y = emission["Diffrate"].to_numpy()
    error = emission["Error"].to_numpy()
    tdm = emission.tdm
    primeira = f"{'#Energy(ev)':4s} {'diff_rate':4s} {'error':4s} TDM={tdm:.3f} au\n"
    primeira += (
        f"# Total Rate {initial} -> S0: {mean_rate:5.2e} +/- {error_rate:5.2e} s^-1\n"
    )
    primeira += f"#Epsilon: {eps:.3f} nr: {refractive_index:.3f}\n"
    arquivo = nemo.tools.naming(f"differential_rate_{initial.upper()}.lx")
    with open(arquivo, "w", encoding="utf-8") as emi_spectrum:
        emi_spectrum.write(primeira)
        for i, eng in enumerate(energy):
            text = f"{eng:.6f} {mean_y[i]:.6e} {error[i]:.6e}\n"
            emi_spectrum.write(text)
    print(f"Spectrum printed in the {arquivo} file")


#######################################################################################


###CALCULATES WEIGHTED AVERAGES WHEN POSSIBLE##########################################
def means(variable, weight, ensemble_mean=False):
    if ensemble_mean:
        try:
            mean = np.mean(variable, axis=0)
        except (IndexError,ZeroDivisionError):
            mean = np.mean(variable)
    else:
        try:
            mean = np.average(variable, axis=0, weights=weight)
        except ZeroDivisionError:
            weight = np.where(np.sum(weight, axis=0) == 0, 1, weight)
            mean = np.average(variable, axis=0, weights=weight)
        except IndexError:
            mean = np.average(variable, weights=weight)
    return mean


########################################################################################


###FORMATS RATES AND ERRORS IN THE SAME EXPONENT########################################
def format_rate(rate, delta_rate):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exp = np.nan_to_num(np.floor(np.log10(rate)))
    try:
        exp[exp < -99] = -99
    except TypeError:
        exp = max(exp, -99)
    pre_r = rate / 10**exp
    pre_dr = delta_rate / 10**exp
    return pre_r, pre_dr, exp


#########################################################################################

get_energies = {'tddft': nemo.parser.pega_energias, 'eom-ccsd': nemo.eom.pega_energias}
get_oscs = {'tddft': nemo.parser.pega_oscs, 'eom-ccsd': nemo.eom.pega_oscs}
get_avg_socs = {'tddft': nemo.parser.avg_socs, 'eom-ccsd': nemo.eom.avg_socs}
get_phosph_osc = {'tddft': nemo.parser.phosph_osc, 'eom-ccsd': nemo.eom.phosph_osc}


def _build_gather_dataframe(initial, files, total_states, calculation_type, eps_i, nr_i,
                            correction="both"):
    """Build the gather_data dataframe from parsed log-file data."""
    formats = {}
    n_state = int(initial[1:]) - 1
    alphaopt1 = nemo.tools.get_alpha(nr_i**2)
    alphast1 = nemo.tools.get_alpha(eps_i)
    parse_energies = get_energies[calculation_type]
    dipole_rows = []
    if calculation_type == "tddft":
        parse_energies = partial(parse_energies, correction=correction, return_dipoles=True)
    else:
        parse_energies = partial(parse_energies, return_dipoles=True)
    (
        numbers,
        singlets,
        triplets,
        oscs,
        ss_s,
        ss_t,
        ground_pol,
        y_s,
        y_t,
    ) = analysis(files, total_states, parse_energies, dipole_rows)

    if calculation_type == "tddft":
        ss_s = ss_s / alphaopt1
        ss_t = ss_t / alphaopt1
    gamma_s0 = ground_pol / alphast1
    gamma_s = y_s / alphast1
    gamma_t = y_t / alphast1

    data = pd.DataFrame(numbers, columns=["geometry"])

    for i in range(singlets.shape[1]):
        data[f"e_s{i+1}"] = singlets[:, i]
        formats[f"e_s{i+1}"] = "{:.4f}"
    for i in range(triplets.shape[1]):
        data[f"e_t{i+1}"] = triplets[:, i]
        formats[f"e_t{i+1}"] = "{:.4f}"
    for i in range(ss_s.shape[1]):
        data[f"chi_s{i+1}"] = ss_s[:, i]
        formats[f"chi_s{i+1}"] = "{:.4f}"
    for i in range(ss_t.shape[1]):
        data[f"chi_t{i+1}"] = ss_t[:, i]
        formats[f"chi_t{i+1}"] = "{:.4f}"
    for i in range(gamma_s.shape[1]):
        data[f"gamma_s{i+1}"] = gamma_s[:, i]
        formats[f"gamma_s{i+1}"] = "{:.4f}"
    for i in range(gamma_t.shape[1]):
        data[f"gamma_t{i+1}"] = gamma_t[:, i]
        formats[f"gamma_t{i+1}"] = "{:.4f}"

    data["gamma_s0"] = gamma_s0
    formats["gamma_s0"] = "{:.4f}"

    if "s" in initial.lower():
        if "s0" == initial.lower():
            for i in range(oscs.shape[1]):
                data[f"osc_s{i+1}"] = oscs[:, i]
                formats[f"osc_s{i+1}"] = "{:.5e}"
        else:
            for i in range(oscs.shape[1]):
                data[f"osce_s{i+1}"] = oscs[:, i]
                formats[f"osce_s{i+1}"] = "{:.5e}"

            noscs = get_oscs[calculation_type](
                files, initial, nstates=singlets.shape[1]
            )
            for i in range(noscs.shape[1]):
                data[f"osc_s{n_state+2+i}"] = noscs[:, i]
                formats[f"osc_s{n_state+2+i}"] = "{:.5e}"

        try:
            for i in range(singlets.shape[1]):
                socs_partial = get_avg_socs[calculation_type](
                    files, "singlet", i, nstates=triplets.shape[1]
                )
                for j in range(triplets.shape[1]):
                    data[f"soc_s{i+1}_t{j+1}"] = socs_partial[:, j]
                    formats[f"soc_s{i+1}_t{j+1}"] = "{:.5e}"
        except IndexError:
            pass
    else:
        if calculation_type == "tddft":
            data["diagonalized_soc"] = 1
            formats["diagonalized_soc"] = "{:d}"
        oscs = get_osc_phosph(
            files,
            singlets,
            triplets,
            total_states,
            get_phosph_osc[calculation_type],
        )

        for i in range(oscs.shape[1]):
            data[f"osce_t{i+1}"] = oscs[:, i]
            formats[f"osce_t{i+1}"] = "{:.5e}"

        noscs = get_oscs[calculation_type](
            files, initial, nstates=triplets.shape[1]
        )

        for i in range(noscs.shape[1]):
            data[f"osc_t{n_state+2+i}"] = noscs[:, i]
            formats[f"osc_t{n_state+2+i}"] = "{:.5e}"

        try:
            for i in range(triplets.shape[1]):
                soc_ground = get_avg_socs[calculation_type](files, "ground", i)
                soc_triplet = get_avg_socs[calculation_type](
                    files, "triplet", i, nstates=singlets.shape[1]
                )

                data[f"soc_t{i+1}_s0"] = soc_ground[:, 0]
                formats[f"soc_t{i+1}_s0"] = "{:.5e}"
                for j in range(singlets.shape[1]):
                    data[f"soc_t{i+1}_s{j+1}"] = soc_triplet[:, j]
                    formats[f"soc_t{i+1}_s{j+1}"] = "{:.5e}"
        except IndexError:
            pass

    columns = {}
    for nspin, spin in enumerate("st"):
        values = np.stack([row[nspin] for row in dipole_rows])
        for i in range(values.shape[1]):
            for k, axis in enumerate("xyz"):
                key = f"dmu_{spin}{i+1}_{axis}"
                columns[key] = values[:, i, k]
                formats[key] = "{:.8e}"
    data = pd.concat([data, pd.DataFrame(columns, index=data.index)], axis=1)
    if calculation_type == "tddft":
        packed = []
        for file, es, et in zip(files, singlets, triplets):
            try:
                packed.append(nemo.soc.pack_medium(file, es, et))
            except (ValueError, FileNotFoundError):
                if initial.lower().startswith("t"):
                    raise
                # Singlet-only jobs may omit signed SOC or STS tables.
                packed.append(None)
        if packed and all(packed):
            data["mix_v1"] = packed
            formats["mix_v1"] = "{:s}"
            # Preserve small detunings after CSV round trips.
            for key in formats:
                if key.startswith(("chi_", "gamma_", "dmu_", "e_")):
                    formats[key] = "{:.16g}"
    return data, formats


###SAVES ENSEMBLE DATA#################################################################
def gather_data(initial, save=True, filename=None, source_dir=None, *, correction="both", kbt=None):
    if correction not in nemo.parser.PCM_CORRECTIONS:
        raise ValueError("PCM correction must be 'both' or 'ss'.")
    if kbt is None:
        kbt = nemo.tools.detect_sigma()

    if filename is None:
        files = check_normal("Geometries")
        files = sorted(files, key=lambda pair: _geometry_number(pair, 0))
        total_states, calculation_type = read_cis(files[0])
        output_name = f"Ensemble_{initial.upper()}_.lx"
        eps_i, nr_i = nemo.tools.get_nr()
        data, formats = _build_gather_dataframe(
            initial,
            files,
            total_states,
            calculation_type,
            eps_i,
            nr_i,
            correction=correction,
        )
    else:
        log_path = _resolve_log_file(filename, source_dir=source_dir)
        output_stem = os.path.splitext(os.path.basename(log_path))[0]
        output_name = f"{output_stem}_{initial.upper()}_.lx"
        eps_i, nr_i = nemo.tools.fetch_nr(log_path)
        if eps_i is None or nr_i is None:
            eps_i, nr_i = 1, 1
        with _temporary_geometry_workspace(log_path, staged_name="Geometry-1-.log") as staged_file:
            files = [staged_file]
            total_states, calculation_type = _detect_single_file_setup(staged_file)
            data, formats = _build_gather_dataframe(
                initial,
                files,
                total_states,
                calculation_type,
                eps_i,
                nr_i,
                correction=correction,
            )

    arquivo = output_name
    data["ensemble"] = initial.upper()
    formats["ensemble"] = "{:s}"
    data["kbT"] = kbt
    formats["kbT"] = "{:.4f}"
    cols = data.columns.tolist()
    cols = cols[-2:] + cols[:-2]
    data = data[cols]
    if save:
        temp_data = data.copy()
        for column, fmt in formats.items():
            temp_data[column] = temp_data[column].map(fmt.format)
        temp_data.to_csv(arquivo, index=False)
    return data
#######################################################################################




###PRINTS RATES AND EMISSION SPECTRUM##################################################
def export_results(data, emission, dielec):
    data = data.copy()
    initial = data["Transition"][0].split(">")[0][:-1]
    printa_espectro_emi(
        initial,
        dielec[0],
        dielec[1],
        emission
    )
    pre_r, pre_dr, exp = format_rate(data["Rate(s^-1)"], data["Error(s^-1)"])
    rate = [f"{pre_r[i]:5.2f}e{exp[i]:+03.0f}" for i in range(len(pre_r))]
    error = [f"{pre_dr[i]:5.2f}e{exp[i]:+03.0f}" for i in range(len(pre_dr))]
    headers = [
        i
        for i in data.columns.values
        if i != "Rate(s^-1)" and i != "Error(s^-1)" and i != "Transition"
    ]
    for header in headers:
        if header == "Prob(%)" or header == "AvgConc(%)":
            data[header] = data[header].map("{:.1f}".format)
        else:
            data[header] = data[header].map("{:.3f}".format)
    data["Rate(s^-1)"] = rate
    data["Error(s^-1)"] = error
    arquivo = nemo.tools.naming(f"rates_{initial}_.lx")
    solvent = f"#Epsilon: {dielec[0]:.3f} nr: {dielec[1]:.3f}\n"
    with open(arquivo, "w", encoding="utf-8") as rate_file:
        rate_file.write(solvent + data.to_string(header=True, index=False))
    print(f"Rates are written in the {arquivo} file")


#######################################################################################


def reorder(initial_state, final_state, ss_i, ss_f, gamma_i, gamma_f, socs):
    order_i = np.argsort(initial_state, axis=1, kind="stable")
    order_f = np.argsort(final_state, axis=1, kind="stable")
    socs_complete = socs.reshape(
        socs.shape[0], initial_state.shape[1], final_state.shape[1]
    )
    initial_state = np.take_along_axis(initial_state, order_i, axis=1)
    ss_i = np.take_along_axis(ss_i, order_i, axis=1)
    gamma_i = np.take_along_axis(gamma_i, order_i, axis=1)
    final_state = np.take_along_axis(final_state, order_f, axis=1)
    ss_f = np.take_along_axis(ss_f, order_f, axis=1)
    gamma_f = np.take_along_axis(gamma_f, order_f, axis=1)
    socs_complete = np.take_along_axis(socs_complete, order_i[:, :, None], axis=1)
    socs_complete = np.take_along_axis(socs_complete, order_f[:, None, :], axis=2)
    return initial_state, final_state, ss_i, ss_f, gamma_i, gamma_f, socs_complete


def fix_absent_soc(data):
    columns = data.columns.values
    # check if at least one column contains soc_
    if any("soc_" in i for i in columns):
        return data
    else:
        singlets = [i.split("_")[1] for i in columns if "e_s" in i and "osc" not in i]
        triplets = [i.split("_")[1] for i in columns if "e_t" in i and "osc" not in i]
        for singlet in singlets:
            for triplet in triplets:
                data[f"soc_{singlet}_{triplet}"] = 0
    return data

def fix_absent_triplets(data):
    columns = data.columns.values
    # check if at least one column contains t_
    if any("e_t" in i for i in columns):
        return data
    else:
        singlets = [i.split("_")[1] for i in columns if "e_s" in i and "osc" not in i]
        for singlet in singlets:
            data[f"e_t{singlet[1:]}"] = 0
            data[f"chi_t{singlet[1:]}"] = 0
            data[f"gamma_t{singlet[1:]}"] = 0
    return data


def x_values(mean, std):
    left = max(np.min(mean - 3.5 * std), 0.01)
    right = np.max(mean + 3.5 * std)
    x_axis = np.linspace(left, right, int((right - left) / 0.01))
    return x_axis


def sorting_parameters(*args):
    args = list(args)
    argsort = np.argsort(args[0], axis=1)
    for i in range(len(args)):
        args[i] = np.take_along_axis(args[i], argsort, axis=1)
    return args


def check_number_geoms(data):
    number_geoms = data.shape[0]
    coms = nemo.tools.start_counter()
    if number_geoms != coms:
        print(
            (
                f"There are {coms} inputs and just {number_geoms} log files. "
                "Something is not right! Computing the rates anyway..."
            )
        )
    return number_geoms


def fetch(data, criteria_list):
    regex_list = [re.compile(c) for c in criteria_list]
    columns = [i for i in data.columns.values if all(r.search(i) for r in regex_list)]
    columns.sort(key=lambda column: tuple(
        int(part) if part.isdigit() else part for part in re.split(r"(\d+)", column)
    ))
    filtered_data = data[columns].to_numpy()
    return filtered_data


def total_reorganization_energy(lambda_b, kbt, energies=None, weights=None, fallback=0.28):
    solvent_var = 2 * lambda_b * kbt
    if energies is None:  # Preserve the legacy two-argument API.
        return np.sqrt(solvent_var + kbt**2)
    if len(energies) == 1:
        return np.sqrt(solvent_var + fallback**2)
    n = len(energies)
    solvent_var = np.broadcast_to(solvent_var, energies.shape)
    weights = np.ones_like(energies) if weights is None else np.broadcast_to(weights, energies.shape)
    extra_var = np.full(energies.shape[1:] or (), fallback**2)
    for j in range(extra_var.size):
        w = weights.reshape(n, -1)[:, j]
        active = w > 0
        if not np.any(active):
            continue
        p = w[active] / np.sum(w[active])
        e = energies.reshape(n, -1)[active, j]
        v = solvent_var.reshape(n, -1)[active, j]
        mean = np.sum(p * e)
        total_var = np.sum(p * ((e - mean)**2 + v))
        if total_var == 0:
            continue
        relative_var = v / total_var
        # Amplitudes enter the variance as p**2; N remains the full ensemble size.
        loss = lambda t: (np.sum(p**2 / np.sqrt(relative_var + t))
                          + (1 - 1/n) / np.sqrt(1 + t)
                          - 2*np.sqrt(2) / np.sqrt(2 + t) + 1)
        grid = np.geomspace(1e-12, 16, 65)
        scores = np.array([loss(t) for t in grid])
        best = int(np.argmin(scores))
        slope = lambda t: (-0.5*np.sum(p**2 / (relative_var + t)**1.5)
                           - 0.5*(1 - 1/n)/(1 + t)**1.5 + np.sqrt(2)/(2 + t)**1.5)
        lower, upper = grid[max(best-1, 0)], grid[min(best+1, len(grid)-1)]
        t = (brentq(slope, lower, upper, xtol=1e-14)
             if slope(lower) < 0 < slope(upper) else grid[best])
        if np.all(relative_var > 0) and loss(0) <= loss(t):
            t = 0.0
        extra_var.flat[j] = t * total_var
    return np.sqrt(solvent_var + extra_var)


def rate_and_uncertainty(y_axis):
    with np.errstate(invalid='ignore', divide='ignore'):
        number_geoms = y_axis.shape[0]
        mean_y = np.sum(y_axis, axis=0) / number_geoms
        error = np.sqrt(
            np.sum((y_axis - mean_y) ** 2, axis=0) / (number_geoms * (number_geoms - 1))
        )
    return mean_y, np.nan_to_num(error, nan=0.0)


def select_columns(nstate, *args):
    args = list(args)
    modified = []
    for arg in args:
        arg = arg[:, nstate]
        modified.append(arg)
    return modified


def breakdown_emi(chi_s, chi_t, delta_emi, l_total, individual, labels):
    # make a dataframe with Ss_s and Ss_t
    breakdown = pd.DataFrame(
        np.hstack((chi_s, chi_t)),
        columns=[f"chi_s{i+1}" for i in range(chi_s.shape[1])]
        + [f"chi_t{i+1}" for i in range(chi_t.shape[1])],
    )
    # append a columns with energies named eng
    breakdown["eng"] = delta_emi
    breakdown["sigma"] = l_total
    # append individual to df, use labels as columns
    breakdown = pd.concat([breakdown, pd.DataFrame(individual, columns=labels)], axis=1)
    return breakdown


def lambda_solvent(chi_relative, alphaopt, alphast):
    """Outer-sphere reorganization in eV (Eq. 5); never a signed energy gap."""
    difference = alphast - alphaopt
    if not np.isfinite(difference) or difference < -1e-14:
        raise ValueError("The solvent model requires finite static epsilon >= n**2.")
    chi_relative = np.asarray(chi_relative)
    if np.any(~np.isfinite(chi_relative)) or np.any(chi_relative < 0):
        raise ValueError("Reorganization requires finite nonnegative susceptibility (eV).")
    return chi_relative * (difference if difference > 1e-14 else 0.)


def _dipole_changes(data, spin, nstates):
    """(geometry, vacuum spin rank, xyz); legacy/missing directions stay NaN."""
    cols = [f"dmu_{spin}{i+1}_{axis}" for i in range(nstates) for axis in "xyz"]
    return data.reindex(columns=cols).to_numpy(dtype=float).reshape(len(data), nstates, 3)


def pair_reorganization(chi_i, chi_f, mu_i, mu_f, alphaopt, alphast):
    """Eqs. 3, 5 for one or more endpoints, with numpy broadcasting.

    mu_i/f are *permanent difference* dipoles relative to S0. Only their
    directions enter. A common rotation or reversal leaves the result invariant.
    """
    ci, cf = np.broadcast_arrays(np.asarray(chi_i, float), np.asarray(chi_f, float))
    # Also validates susceptibility and the physical domain before shortcuts.
    isolated = lambda_solvent(ci + cf, alphaopt, alphast)
    if np.any(ci < 0) or np.any(cf < 0):
        raise ValueError("Reorganization requires nonnegative susceptibility (eV).")
    both = (ci > 0) & (cf > 0)
    if not np.any(both) or alphast - alphaopt <= 1e-14:
        return isolated
    u, v = (np.broadcast_to(np.asarray(x, float), ci.shape + (3,))[both]
            for x in (mu_i, mu_f))
    nu, nv = np.linalg.norm(u, axis=-1), np.linalg.norm(v, axis=-1)
    if not (np.all(np.isfinite(nu) & (nu > 0)) and np.all(np.isfinite(nv) & (nv > 0))):
        raise ValueError("Missing or undefined permanent dipole-change direction for a "
                         "nonzero excited-state susceptibility. Regenerate the LX with "
                         "option 7 from two-step Q-Chem logs containing permanent dipoles "
                         "(STS_MOM true), or explicitly request legacy_reorganization=True "
                         "to reproduce the old final-state-only model.")
    # Squared distance avoids a spurious negative at near-perfect cancellation.
    diff = np.sqrt(ci[both])[:, None]*u/nu[:, None] - np.sqrt(cf[both])[:, None]*v/nv[:, None]
    result = np.array(isolated, copy=True)
    result[both] = (alphast - alphaopt) * np.einsum("ij,ij->i", diff, diff)
    return result


###CALCULATES ISC AND EMISSION RATES & SPECTRA#########################################
def rates(initial, dielec, data=None, ensemble_average=False, detailed=False, *,
          correction="both", legacy_reorganization=False, radiative_only=False):
    if data is None:
        data = gather_data(initial, save=True, correction=correction)
        kbt = nemo.tools.detect_sigma()
    else:
        kbt = data["kbT"][0]
    eps, refractive_index = dielec[0], dielec[1]
    alphast2 = nemo.tools.get_alpha(eps)
    alphaopt2 = nemo.tools.get_alpha(refractive_index**2)
    
    data = fix_absent_triplets(data)
    data = fix_absent_soc(data)

    #excited state energies
    singlets = fetch(data, ["^e_s"])
    triplets = fetch(data, ["^e_t"])
    
    #excited state susceptibilities
    chi_s = fetch(data, ["^chi_s(?!0)"])
    chi_t = fetch(data, ["^chi_t"])
    gamma_s = fetch(data, ["^gamma_s(?!0)"])
    gamma_t = fetch(data, ["^gamma_t"])

    n_state = int(initial[1:]) - 1
    initial = initial.lower()
    spin = initial[0]
    other = "t" if spin == "s" else "s"
    if spin == "s":
        ei, ci, gi = singlets, chi_s, gamma_s
        ef, cf, gf = triplets, chi_t, gamma_t
    else:
        ei, ci, gi = triplets, chi_t, gamma_t
        ef, cf, gf = singlets, chi_s, gamma_s

    equilibrium_energies = ei - (ci + gi) * alphast2
    source_order = np.argsort(equilibrium_energies, axis=1, kind="stable")
    source = source_order[:, n_state]
    rows = np.arange(len(source))
    initial_state = equilibrium_energies[rows, source]
    chi_i = ci[rows, source]

    pairs = data.attrs.get("fc", {})
    if pairs and (len(data) != 1 or source[0] != n_state or
                  initial.upper() != data.ensemble.iloc[0]):
        raise ValueError("FC initial root changed under solvent ordering. Recheck state identity.")
    ground = pairs.get("S0")
    # Emission Calculations
    constante = (
        (refractive_index**2)
        * (E_CHARGE**2)
        / (2 * np.pi * HBAR_EV * MASS_E * (LIGHT_SPEED**3) * EPSILON_0)
    )
    if spin == "t":
        constante *= 1 / 3
    lambda_be = lambda_solvent(chi_i, alphaopt2, alphast2)
    delta_emi = initial_state + data["gamma_s0"].to_numpy() * alphast2 - lambda_be
    oscs = fetch(data, [rf"^osce_{spin}\d+$"])[rows, source]
    # Keep reference transition dipoles fixed at the corrected photon energies.
    strength = oscs / ei[rows, source]
    oscs = oscs * delta_emi / ei[rows, source]

    spin_free_gap, spin_free_lambda = delta_emi, lambda_be
    if "mix_v1" in data and not legacy_reorganization:
        optical = np.array([
            nemo.soc.optical_states(row, alphast2, alphaopt2, f"{spin}{i+1}")[
                int(spin == "t")][i + int(spin == "s")]
            for (_, row), i in zip(data.iterrows(), source)
        ])
        delta_emi, oscs, mixed_chi, _ = optical.T
        strength = oscs / delta_emi
        lambda_be = lambda_solvent(mixed_chi, alphaopt2, alphast2)

    radiative_width = constante * delta_emi**2 * oscs
    radiative_rate = radiative_width / HBAR_EV
    l_total = total_reorganization_energy(lambda_be, kbt, delta_emi, radiative_width)
    tdm = nemo.tools.calc_tdm(oscs, delta_emi, radiative_width)
    x_axis = x_values(delta_emi, l_total)
    y_axis = radiative_rate[:, np.newaxis] * nemo.tools.gauss(
        x_axis, delta_emi[:, np.newaxis], l_total[:, np.newaxis]
    )
    if ground is not None:
        if "ht_field" in ground and not np.allclose(
                ground["ht_field"], [alphast2, alphaopt2], atol=1e-12, rtol=0):
            raise ValueError("Rebuild HT with ht_dielec set to this solvent")
        if "mix_v1" in data and not legacy_reorganization:
            if "ht_mu" in ground and spin == "t" and "ht_field" not in ground and alphast2:
                warnings.warn("T1 HT moments use vacuum SOC. Rebuild with ht_dielec=(epsilon, n).")
            # Apply only the vertical SOC shift, preserving the FC 0-0 reference.
            ground = dict(ground, e00=ground["e00"]-float(delta_emi[0]-spin_free_gap[0])
                          +float(lambda_be[0]-spin_free_lambda[0]), chi=float(mixed_chi[0]))
        x_axis, density, gap, sigma_fc = vibronic.optical_band(
            ground, alphast2, alphaopt2, kbt, emission=True)
        if "ht_mu" in ground:
            strength = np.array([2/(3*HA)])
            tdm = np.sqrt(max(0., ground["ht_mu"][0].real))
        y_axis = constante / HBAR_EV * strength[:, None] * x_axis**3 * density
        radiative_rate = np.array([trapezoid(y_axis[0], x_axis)])
        radiative_width = radiative_rate*HBAR_EV
        delta_emi, l_total = np.array([gap]), np.array([sigma_fc])
    number_geoms = y_axis.shape[0]
    mean_y, error = rate_and_uncertainty(y_axis)
    emi_rate, emi_error = rate_and_uncertainty(radiative_rate)
    gap_emi = means(delta_emi, radiative_width, ensemble_average)
    mean_emi_coupling = 1000 * means(
        np.sqrt(radiative_width / (2 * np.pi)), radiative_width, ensemble_average
    )
    mean_sigma_emi = means(l_total, radiative_width, ensemble_average)
    mean_part_emi = ((100 if ensemble_average else
                      100*np.sum(radiative_rate)**2/(number_geoms*np.sum(radiative_rate**2)))
                     if np.any(radiative_rate) else 0)
    emi = np.hstack(
        (x_axis[:, np.newaxis], mean_y[:, np.newaxis], error[:, np.newaxis])
    )
    emi = pd.DataFrame(emi, columns=["Energy", "Diffrate", "Error"])
    emi.tdm = tdm
    emi.rate = emi_rate
    emi.error = emi_error

    if radiative_only:
        return emi

    # Checks number of logs
    if data is None:
        check_number_geoms(data)
    # Intersystem Crossing Rates

    # Evaluate and rank the targets in the selected source's frozen solvent field.
    socs = fetch(data, [rf"^soc_{spin}\d+_{other}[1-9]\d*$"])
    couplings = socs.reshape(number_geoms, ci.shape[1], cf.shape[1])[rows, source]
    if legacy_reorganization:
        lambda_b = lambda_solvent(cf, alphaopt2, alphast2)
    else:
        ui = _dipole_changes(data, spin, ci.shape[1])[rows, source]
        uf = _dipole_changes(data, other, cf.shape[1])
        lambda_b = pair_reorganization(chi_i[:, None], cf,
                                       ui[:, None, :], uf, alphaopt2, alphast2)
    ef_neq = ef - (gf + cf) * alphast2 + lambda_b
    target_order = np.argsort(ef_neq, axis=1, kind="stable")
    delta, socs_complete, lambda_b = [
        np.take_along_axis(x, target_order, axis=1) for x in
        (ef_neq - initial_state[:, None], couplings, lambda_b)
    ]
    ci = np.take_along_axis(ci, source_order, axis=1)
    cf = np.take_along_axis(cf, target_order, axis=1)
    chi_s, chi_t = (ci, cf) if spin == "s" else (cf, ci)
    final = [f"{other.upper()}{j+1}" for j in range(ef.shape[1])]
    if spin == "t":
        # Ground-state reorganization equals chi_i*(alpha_st-alpha_opt).
        # ISC uses signed E_f(neq)-E_i(eq), opposite the emitted photon energy.
        socs_s0 = fetch(data, [r"^soc_t\d+_s0$"])[rows, source]
        socs_complete = np.column_stack((socs_s0, socs_complete))
        ground_gap = spin_free_gap if legacy_reorganization else -spin_free_gap
        delta = np.column_stack((ground_gap, delta))
        lambda_b = np.column_stack((spin_free_lambda, lambda_b))
        final = ["S0"] + final

    sigma = total_reorganization_energy(lambda_b, kbt, delta, socs_complete**2, fallback=kbt)
    y_axis = (
        (2 * np.pi / HBAR_EV) * (socs_complete**2) * nemo.tools.gauss(delta, 0, sigma)
    )
    fc_transitions = {}
    for target, pair in pairs.items():
        if target == "S0":
            if spin != "t":
                continue
            column = 0
        else:
            # Vacuum root identity follows the same permutation as its SOC.
            column = int(np.flatnonzero(target_order[0] == int(target[1:])-1)[0])
            column += int(spin == "t")
            socs_complete[0, column] = np.sqrt(pair["soc2"])
        # An FC pair follows its vacuum root even when the displayed
        # target rank changes in the nonequilibrium solvent field.
        fc_transitions[f"{initial.upper()}~>{target}"] = f"{initial.upper()}~>{final[column]}"
        density0, delta[0, column], sigma[0, column] = vibronic.resonance(
            pair, alphast2, alphaopt2, kbt, "ht_soc" if "ht_soc" in pair else "corr")
        if "ht_soc" in pair:
            socs_complete[0, column] = np.sqrt(max(0., pair["ht_soc"][0].real))
        else:
            density0 *= socs_complete[0, column]**2
        y_axis[0, column] = 2*np.pi/HBAR_EV * density0
    if ground is not None and "ic" in ground:
        density0, gap, broadening = vibronic.resonance(ground, alphast2, alphaopt2, kbt, "ic")
        y_axis = np.column_stack((y_axis, [2*np.pi/HBAR_EV * density0]))
        delta = np.column_stack((delta, [gap]))
        sigma = np.column_stack((sigma, [broadening]))
        socs_complete = np.column_stack((socs_complete, [np.sqrt(ground["ic"][0].real)]))
        final.append("S0")
        fc_transitions["S1~>S0"] = "S1~>S0"
    if spin == "t":
        y_axis /= 3  # Average the spin-summed rate over the three initial sublevels.
    tau_D = (refractive_index**2 / eps)*1e-12
    g_ad = 0#np.nan_to_num((2 * np.pi * (socs_complete**2) * tau_D)/ (HBAR_EV * lambda_b))
    y_axis =  y_axis / (1 + g_ad)
    individual = np.column_stack((radiative_rate, y_axis))
    number_geoms = y_axis.shape[0]
    rate, error = rate_and_uncertainty(y_axis)
    total = emi_rate + np.sum(rate)
    results = np.array(
        [
            [
                emi_rate,
                emi_error,
                100 * emi_rate / total if total else 0,
                gap_emi,
                mean_emi_coupling,
                mean_sigma_emi,
                mean_part_emi,
            ]
        ]
    )
    mean_gap = means(delta, y_axis, ensemble_average)[:, np.newaxis]
    mean_soc = 1000 * means(socs_complete, y_axis, ensemble_average)[:, np.newaxis]
    mean_sigma = means(sigma, y_axis, ensemble_average)[:, np.newaxis]
    #mean_g = means(g_ad, y_axis, ensemble_average)[:, np.newaxis]
    #print(np.round(mean_g, 3))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        mean_part = np.nan_to_num(100 * rate / means(y_axis, y_axis, ensemble_average), posinf=100)
    rate = rate[:, np.newaxis]
    error = error[:, np.newaxis]
    labels = [f"{initial.upper()}->S0"] + [f"{initial.upper()}~>{j}" for j in final]
    labels = np.array(labels)
    results_isc = np.hstack(
        (
            rate,
            error,
            100 * rate / total if total else np.zeros_like(rate),
            mean_gap,
            mean_soc,
            mean_sigma,
            mean_part[:, np.newaxis],
        )
    )
    results = np.vstack((results, results_isc))
    results = pd.DataFrame(
        results,
        columns=[
            "Rate(s^-1)",
            "Error(s^-1)",
            "Prob(%)",
            "AvgDE+L(eV)",
            "AvgCoupling(meV)",
            "AvgSigma(eV)",
            "AvgConc(%)",
        ],
    )
    results.insert(0, "Transition", labels)
    if pairs:
        if ground is not None:
            fc_transitions[f"{initial.upper()}->S0"] = f"{initial.upper()}->S0"
        results.attrs["fc_transitions"] = fc_transitions
    if detailed:
        breakdown = breakdown_emi(
            chi_s, chi_t, delta_emi, l_total, individual, labels
        )
        return results, emi, breakdown
    else:
        return results, emi


#########################################################################################


def save_absorption_spectrum(
    initial, eps, refractive_index, x_axis, mean_y, sigma, labels
):
    arquivo = nemo.tools.naming(f"cross_section_{initial.upper()}_.lx")
    primeira = (
        f"{'Energy(ev)':8s} {'cross_section(A^2)':8s} {'error(A^2)':8s}\n"
        f"Absorption from State: {initial.upper()}\n"
        f"Epsilon: {eps:.3f} nr: {refractive_index:.3f}\n"
    )
    labels = [f"{i:14s}" for i in labels]
    primeira += " ".join(labels)
    fmt = ["%14.6e" for i in range(0, mean_y.shape[1])]
    fmt = " ".join(fmt)
    np.savetxt(
        arquivo,
        np.hstack((x_axis[:, np.newaxis], mean_y, sigma[:, np.newaxis])),
        fmt="%14.6f " + fmt + " %14.6e",
        header=primeira,
    )
    print(f"Spectrum printed in the {arquivo} file")


def make_breakdown(
    initial, spin, num, oscs, deltae_lambda, chis, l_total
):
    # concatenate oscs[:,:,0] with DE[:,:,0] and ds
    colunas = [
        f"{initial.upper()}->{spin.upper()}{i}"
        for i in range(num + 1, num + oscs.shape[1] + 1)
    ]
    colunas += [
        f"eng_{spin}{i}" for i in range(num + 1, num + deltae_lambda.shape[1] + 1)
    ]
    colunas += [f"chi_{spin}{i}" for i in range(num + 1, num + chis.shape[1] + 1)]
    colunas += [f"sigma_{spin}{i}" for i in range(num + 1, num + l_total.shape[1] + 1)]
    # concatenate oscs[:,:,0] with DE[:,:,0] and ds
    breakdown = pd.DataFrame(
        np.hstack(
            (
                oscs[:, :, 0],
                deltae_lambda[:, :, 0],
                chis ,
                l_total[:, :, 0],
            )
        ),
        columns=colunas,
    )
    return breakdown


def another_dimension(nstates, *args):
    args = list(args)
    new_args = []
    for arg in args:
        new_args.append(arg[:, :nstates, np.newaxis])
    return new_args

###COMPUTES ABSORPTION SPECTRA###########################################################
def absorption(initial, dielec, data=None, save=False, detailed=False, nstates=-1, *,
               correction="both", legacy_reorganization=False):
    if data is None:
        data = gather_data(initial, save=True, correction=correction)
        kbt = nemo.tools.detect_sigma()
    else:
        kbt = data["kbT"][0]
    eps, refractive_index = dielec[0], dielec[1]
    alphast2 = nemo.tools.get_alpha(eps)
    alphaopt2 = nemo.tools.get_alpha(refractive_index**2)
    
    initial = initial.lower()
    spin = initial[0]
    num = int(initial[1:])

    # excited state energies
    engs = fetch(data, [f"^e_{spin}"])

    #ground state susceptibility
    gamma_s0 = data['gamma_s0'].to_numpy()
    gamma_s0 = gamma_s0[:, np.newaxis]
    
    #excited state susceptibilities
    chis = fetch(data, [f"^chi_{spin}(?!0)"])
    gammas = fetch(data, [f"^gamma_{spin}(?!0)"])

    #oscillator strengths
    oscs = fetch(data, ["^osc_"])
    
    constante = (
        (np.pi * (E_CHARGE**2) * HBAR_EV)
        / (2 * refractive_index * MASS_E * LIGHT_SPEED * EPSILON_0)
        * 1e20
    )
    
    
    engs = engs[:, num:]
    chis = chis[:, num:]
    gammas = gammas[:, num:]
    
    lambda_b = lambda_solvent(chis, alphaopt2, alphast2)

    if initial == "s0":
        deltae_lambda =   engs + (gamma_s0 - gammas) * alphast2 - chis * alphaopt2 

    else:
        # LX stores ESA oscillator strengths for the nominal initial root.
        base = fetch(data, [rf"\be_{initial}\b"])
        chi_i = fetch(data, [rf"\bchi_{initial}\b"])
        gamma_i = fetch(data, [rf"\bgamma_{initial}\b"])
        initial_state = base - (gamma_i + chi_i) * alphast2 
        if not legacy_reorganization:
            moments = _dipole_changes(data, spin, chis.shape[1] + num)
            lambda_b = pair_reorganization(chi_i, chis, moments[:, num-1:num],
                                           moments[:, num:], alphaopt2, alphast2)
        final_state = engs - (gammas + chis) * alphast2 + lambda_b
        deltae_lambda = final_state - initial_state

    # Keep vacuum transition dipoles fixed at the corrected transition energies.
    vacuum_gap = engs if initial == "s0" else engs - base
    oscs = oscs * deltae_lambda / vacuum_gap
    if initial == "s0" and "mix_v1" in data and not legacy_reorganization:
        original_abs = deltae_lambda
        mixed = np.stack([nemo.soc.optical_states(row, alphast2, alphaopt2)[0][1:]
                          for _, row in data.iterrows()])
        deltae_lambda, oscs, chis, _ = np.moveaxis(mixed, 2, 0)
        lambda_b = lambda_solvent(chis, alphaopt2, alphast2)

    fc_pair = data.attrs.get("fc", {}).get("S1") if initial == "s0" else None
    if fc_pair is not None:
        if "ht_field" in fc_pair and not np.allclose(
                fc_pair["ht_field"], [alphast2, alphaopt2], atol=1e-12, rtol=0):
            raise ValueError("Rebuild HT with ht_dielec set to this solvent")
        if "mix_v1" in data and not legacy_reorganization:
            shift = float(deltae_lambda[0, 0]-original_abs[0, 0])
            shift -= (chis[0, 0]-fc_pair["chi"])*(alphast2-alphaopt2)
            fc_pair = dict(fc_pair, e00=fc_pair["e00"]+shift, chi=chis[0, 0])
        fc_column = int(np.flatnonzero(np.argsort(deltae_lambda[0]) == 0)[0])
        strength = oscs[0, 0]/deltae_lambda[0, 0]
    # Sorting states by energy
    deltae_lambda, oscs, lambda_b, chis = sorting_parameters(
        deltae_lambda, oscs, lambda_b, chis
    )
    l_total = total_reorganization_energy(lambda_b, kbt, deltae_lambda, oscs)
    x_axis = x_values(deltae_lambda, l_total)
    if nstates == -1:
        nstates = deltae_lambda.shape[1]
    if fc_pair is not None and fc_column < nstates:
        band, density, gap, broadening = vibronic.optical_band(fc_pair, alphast2, alphaopt2, kbt)
        step = min(.01, band[1]-band[0])
        x_axis = np.arange(min(band[0], x_axis.min()), max(band[-1], x_axis.max())+step, step)
    # Add extra dimension to DE and Ltotal to match x shape
    deltae_lambda, l_total, oscs, lambda_b = another_dimension(
        nstates, deltae_lambda, l_total, oscs, lambda_b
    )
    y_axis = constante * oscs * nemo.tools.gauss(x_axis, deltae_lambda, l_total)
    if fc_pair is not None and fc_column < nstates:
        if "ht_mu" in fc_pair:
            strength = 2/(3*HA)
        y_axis[0, fc_column] = (constante*strength*x_axis *
                                np.interp(x_axis, band, density, left=0, right=0))
        deltae_lambda[0, fc_column, 0] = gap
        l_total[0, fc_column, 0] = broadening
        oscs[0, fc_column, 0] = (strength*trapezoid(band*density, band)
                                 if "ht_mu" in fc_pair else strength*gap)
    mean_y, _ = rate_and_uncertainty(y_axis)
    # Sum transitions before averaging to retain their covariance.
    _, sigma = rate_and_uncertainty(np.sum(y_axis, axis=1))
    mean_y = mean_y.T
    total = np.sum(mean_y, axis=1)
    # append total to mean_y
    mean_y = np.append(mean_y, total[:, np.newaxis], axis=1)

    # make dataframe
    labels = [
        initial[0].upper() + str(int(initial[1:]) + i + 1)
        for i in range(0, mean_y.shape[1] - 1)
    ]
    labels += ["Total", "Error"]
    labels = ["Energy"] + labels
    abs_spec = pd.DataFrame(
        np.hstack((x_axis[:, np.newaxis], mean_y, sigma[:, np.newaxis])), columns=labels
    )

    if save:
        save_absorption_spectrum(
            initial, eps, refractive_index, x_axis, mean_y, sigma, labels
        )
    if detailed:
        breakdown = make_breakdown(
            initial, spin, num, constante*oscs, deltae_lambda, chis[:,:nstates], l_total
        )
        return abs_spec, breakdown
    return abs_spec


class Ensemble(object):
    def __init__(self, file, name='', *, legacy_reorganization=False):
        self.legacy_reorganization = legacy_reorganization
        data = storage.read_lx(file)
        initial = data['ensemble'][0]
        self.data = data
        self.initial = initial
        self.name = name

    def rate(self, dielec, ensemble_average=False):
        results, _ = rates(
            self.initial,
            dielec,
            self.data,
            ensemble_average=ensemble_average,
            detailed=False, legacy_reorganization=self.legacy_reorganization
        )
        return results

    def emission(self, dielec, wavelength=False, corrected=False):
        if not corrected:
            # S_n/T_n -> S0 does not require the direction of either dipole.
            emi = rates(self.initial, dielec, self.data, radiative_only=True)
            return self.emi2wavelength(emi) if wavelength else emi
        _, emi, breakdown = rates(self.initial, dielec, self.data, ensemble_average=False, detailed=True, legacy_reorganization=self.legacy_reorganization)
        if "S0" in self.data.attrs.get("fc", {}):
            # One geometry has one overall yield, hence no change of band shape.
            peak = emi["Diffrate"].max()
            if peak:
                emi["Diffrate"] /= peak
            return self.emi2wavelength(emi) if wavelength else emi
        #get column that contains "->"
        kr = breakdown.loc[:, breakdown.columns.str.contains("->")].iloc[:, 0].to_numpy()
        #get all columns that contain "~>" and sum them
        knr = breakdown.loc[:, breakdown.columns.str.contains("~>")].sum(axis=1).to_numpy()
        phi = kr / (kr + knr)
        engs = breakdown["eng"].to_numpy()
        sigmas = breakdown["sigma"].to_numpy()
        x_axis = x_values(engs, sigmas)
        spec = phi[:, np.newaxis] * nemo.tools.gauss(x_axis, engs[:,np.newaxis], sigmas[:,np.newaxis])
        mean_y, error = rate_and_uncertainty(spec)
        error /= mean_y.max()
        mean_y /= mean_y.max()
        emi = pd.DataFrame(np.hstack((x_axis[:, np.newaxis], mean_y[:, np.newaxis], error[:, np.newaxis])), columns=["Energy", "Diffrate", "Error"])


        if wavelength:
            emi = self.emi2wavelength(emi)
        return emi

    def complete_emi(self, dielec, ensemble_average=False, wavelength=False):
        results, emi, breakdown = rates(self.initial, dielec, self.data, ensemble_average=ensemble_average, detailed=True, legacy_reorganization=self.legacy_reorganization)
        if wavelength:
            emi = self.emi2wavelength(emi)
        breakdown.insert(0, 'Geometry', self.data['geometry'].astype(int))
        return results, emi, breakdown

    def complete_abs(self, dielec, nstates=-1, wavelength=False, extinction=False):
        abs_spec, breakdown = absorption(self.initial, dielec, self.data, nstates=nstates, save=False, detailed=True, legacy_reorganization=self.legacy_reorganization)
        if wavelength:
            abs_spec = self.abs2wavelength(abs_spec)
        if extinction:
            abs_spec = self.abs2extinction(abs_spec)
        breakdown.insert(0, 'Geometry', self.data['geometry'].astype(int))
        return abs_spec, breakdown

    def absorption(self, dielec, nstates=-1, wavelength=False, extinction=False):
        abs_spec = absorption(self.initial, dielec, data=self.data, nstates=nstates, save=False, detailed=False, legacy_reorganization=self.legacy_reorganization)
        if wavelength:
            abs_spec = self.abs2wavelength(abs_spec)
        if extinction:
            abs_spec = self.abs2extinction(abs_spec)
        return abs_spec

    def breakdown(self, dielec):
        if self.initial == 'S0':
            _, breakdown = absorption(self.initial, dielec, data=self.data, save=False, detailed=True, legacy_reorganization=self.legacy_reorganization)
        else:
            _, _, breakdown = rates(self.initial, dielec, self.data, ensemble_average=False, detailed=True, legacy_reorganization=self.legacy_reorganization)
        breakdown.insert(0, 'Geometry', self.data['geometry'].astype(int))
        return breakdown

    def save(self, dielec, mode):
        if mode == 'emi':
            results, emi = rates(self.initial, dielec, self.data, ensemble_average=False, detailed=False, legacy_reorganization=self.legacy_reorganization)
            export_results(results, emi, dielec)
        elif mode == 'abs':
            _ = absorption(self.initial, dielec, data=self.data, save=True, detailed=False, legacy_reorganization=self.legacy_reorganization)

    def emi2wavelength(self, emi):
        """Convert emission density per eV to density per nm, in place.

        Keep the historical column names and row order. An increasing energy
        grid therefore becomes a decreasing wavelength grid.
        """
        hc_ev_nm = 1239.84193
        energy_ev = emi['Energy'].to_numpy()
        # I_lambda d(lambda) = I_E |dE|; |dE/d(lambda)| = E**2 / (hc).
        jacobian = energy_ev**2 / hc_ev_nm
        emi['Energy'] = hc_ev_nm / energy_ev
        emi['Diffrate'] = emi['Diffrate'] * jacobian
        emi['Error'] = emi['Error'] * jacobian
        return emi
    
    def abs2wavelength(self, abs_spec):
        abs_energy = abs_spec['Energy'].to_numpy()
        abs_spec['Energy'] = 1239.84193 / abs_energy
        return abs_spec

    def abs2extinction(self, abs_spec):
        # Convert cross section (A^2) to molar extinction coefficient (M^-1 cm^-1)
        NA = 6.02214076e23  # Avogadro's number
        abs_spec_ext = abs_spec.copy()
        for col in abs_spec_ext.columns:
            if col != 'Energy':
                abs_spec_ext[col] = abs_spec_ext[col] * (1e-16) * NA / (1000 * np.log(10))
        return abs_spec_ext

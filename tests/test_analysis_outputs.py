import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import trapezoid

import nemo
from nemo.nemo import Molecule


SOLVENT = (2.38, 1.49)
TESTS_DIR = Path(__file__).resolve().parent
DATASET_DIRS = {
    "tddft": TESTS_DIR / "tddft",
    "eom-ccsd": TESTS_DIR / "eom-ccsd",
}


def assert_valid_dataframe(df: pd.DataFrame, name: str) -> None:
    assert isinstance(df, pd.DataFrame), f"{name} did not return a pandas DataFrame"
    assert not df.empty, f"{name} returned an empty DataFrame"

    nan_cols = df.columns[df.isna().any()].tolist()
    assert not nan_cols, f"{name} contains NaN values in columns: {nan_cols}"

    numeric_df = df.select_dtypes(include=[np.number])
    assert not numeric_df.empty, f"{name} has no numeric columns to validate"

    # Validate column-wise to avoid pandas mixed-dtype consolidation warnings.
    bad_cols = [
        col
        for col in numeric_df.columns
        if not np.isfinite(numeric_df[col].to_numpy()).all()
    ]
    assert not bad_cols, f"{name} contains non-finite values in columns: {bad_cols}"


@pytest.fixture(scope="module", params=["tddft", "eom-ccsd"], ids=["tddft", "eom-ccsd"])
def generated_ensembles(request):
    """
    Run gather_data once from the tests directory so the Ensemble_*.lx files
    are created inside tests/.
    """
    dataset_name = request.param
    dataset_dir = DATASET_DIRS[dataset_name]
    geom_dir = dataset_dir / "Geometries"
    freq_file = dataset_dir / "freqs1.log"
    mag_file = dataset_dir / "Magnitudes_300K_.lx"

    expected_ensemble_files = {
        "s0": dataset_dir / "Ensemble_S0_.lx",
        "s1": dataset_dir / "Ensemble_S1_.lx",
        "t1": dataset_dir / "Ensemble_T1_.lx",
    }

    assert geom_dir.exists(), f"Missing folder: {geom_dir}"
    assert geom_dir.is_dir(), f"{geom_dir} is not a directory"
    assert freq_file.exists(), f"Missing file: {freq_file}"
    assert mag_file.exists(), f"Missing file: {mag_file}"

    old_cwd = Path.cwd()
    try:
        # gather_data should see ./Geometries and write ./Ensemble_*.lx in this dataset folder.
        os.chdir(dataset_dir)

        for state in ["s0", "s1", "t1"]:
            nemo.analysis.gather_data(state, save=True)

        for state, filepath in expected_ensemble_files.items():
            assert filepath.exists(), f"Ensemble generation failed for {state}: {filepath.name} was not created"
            assert filepath.is_file(), f"Expected file was not created for {state}: {filepath}"
            assert filepath.stat().st_size > 0, f"Generated file is empty for {state}: {filepath.name}"

        molecule = Molecule(
            str(expected_ensemble_files["s0"]),
            str(expected_ensemble_files["s1"]),
            str(expected_ensemble_files["t1"]),
            name=dataset_name,
        )

        ensembles = {
            "molecule": molecule,
            "dataset_name": dataset_name,
            "dataset_dir": dataset_dir,
        }

        os.chdir(old_cwd)
        yield ensembles

    finally:
        os.chdir(old_cwd)
        for filepath in expected_ensemble_files.values():
            filepath.unlink(missing_ok=True)


def test_ensemble_files_are_generated(generated_ensembles):
    dataset_dir = generated_ensembles["dataset_dir"]
    expected_ensemble_files = {
        "s0": dataset_dir / "Ensemble_S0_.lx",
        "s1": dataset_dir / "Ensemble_S1_.lx",
        "t1": dataset_dir / "Ensemble_T1_.lx",
    }
    for state, filepath in expected_ensemble_files.items():
        assert filepath.exists(), f"{filepath.name} was not generated for {state}"
        assert filepath.stat().st_size > 0, f"{filepath.name} is empty for {state}"


def test_s0_absorption_default(generated_ensembles):
    absorption = generated_ensembles["molecule"].absorption("S0", SOLVENT)
    assert_valid_dataframe(absorption, "s0.absorption(solvent)")


def test_s0_absorption_wavelength_extinction(generated_ensembles):
    absorption = generated_ensembles["molecule"].absorption(
        "S0",
        SOLVENT,
        wavelength=True,
        extinction=True,
    )
    assert_valid_dataframe(
        absorption,
        "s0.absorption(solvent, wavelength=True, extinction=True)",
    )


def test_s1_rates(generated_ensembles):
    rates = generated_ensembles["molecule"].rate("S1", SOLVENT)
    assert_valid_dataframe(rates, "s1.rate(solvent)")
    assert "AvgCoupling(meV)" in rates.columns


def test_s1_absorption(generated_ensembles):
    absorption = generated_ensembles["molecule"].absorption("S1", SOLVENT)
    assert_valid_dataframe(absorption, "s1.absorption(solvent)")


def test_s1_emission_default(generated_ensembles):
    fluor = generated_ensembles["molecule"].emission("S1", SOLVENT)
    assert_valid_dataframe(fluor, "s1.emission(solvent)")


def test_emission_wavelength_conserves_area_and_metadata():
    # A flat per-eV photon density must be four times higher at hc/4 than
    # at hc/2 on the wavelength axis. A normalized peak would hide area loss.
    e = np.linspace(2.0, 4.0, 10001)
    energy = pd.DataFrame({"Energy": e, "Diffrate": np.ones_like(e),
                           "Error": np.full_like(e, 0.075)})
    energy.rate, energy.error, energy.tdm = 12.0, 0.1, 0.2
    converted = nemo.analysis.Ensemble.__new__(nemo.analysis.Ensemble).emi2wavelength(energy)
    assert converted is energy
    assert (converted.rate, converted.error, converted.tdm) == (12.0, 0.1, 0.2)
    wavelength = converted["Energy"].to_numpy()
    np.testing.assert_allclose(wavelength, 1239.84193 / e)
    expected = 1239.84193 / wavelength**2
    np.testing.assert_allclose(converted.Diffrate, expected)
    np.testing.assert_allclose(converted.Error, 0.075 * expected)
    np.testing.assert_allclose(trapezoid(converted.Diffrate[::-1], wavelength[::-1]),
                               2.0, rtol=1e-8)


def test_s1_emission_wavelength(generated_ensembles):
    molecule = generated_ensembles["molecule"]
    result_e, e, bd_e = molecule.complete_emi("S1", SOLVENT)
    result_nm, nm, bd_nm = molecule.complete_emi("S1", SOLVENT, wavelength=True)
    pd.testing.assert_frame_equal(result_e, result_nm)
    pd.testing.assert_frame_equal(bd_e, bd_nm)
    np.testing.assert_allclose(nm.Energy, 1239.84193 / e.Energy)
    np.testing.assert_allclose(nm.Diffrate, e.Diffrate * e.Energy**2 / 1239.84193)
    np.testing.assert_allclose(nm.Error, e.Error * e.Energy**2 / 1239.84193)
    assert nm.rate == e.rate
    pd.testing.assert_frame_equal(molecule.emission("S1", SOLVENT, wavelength=True), nm)
    pd.testing.assert_frame_equal(molecule.emi2wavelength("S1", e), nm)
    ens = molecule.ensemble("S1")
    e_yield = ens.emission(SOLVENT, corrected=True)
    nm_yield = ens.emission(SOLVENT, wavelength=True, corrected=True)
    np.testing.assert_allclose(nm_yield.Diffrate,
                               e_yield.Diffrate * e_yield.Energy**2 / 1239.84193)


def test_t1_rates(generated_ensembles):
    rates_t1 = generated_ensembles["molecule"].rate("T1", SOLVENT)
    assert_valid_dataframe(rates_t1, "t1.rate(solvent)")
    assert "AvgCoupling(meV)" in rates_t1.columns


def test_t1_emission(generated_ensembles):
    phosph = generated_ensembles["molecule"].emission("T1", SOLVENT)
    assert_valid_dataframe(phosph, "t1.emission(solvent)")


def test_s1_breakdown(generated_ensembles):
    details = generated_ensembles["molecule"].breakdown("S1", SOLVENT)
    assert_valid_dataframe(details, "s1.breakdown(solvent)")

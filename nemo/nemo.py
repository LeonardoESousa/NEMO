"""Convenience object API for working with NEMO ensemble files."""

import os
import re
from collections.abc import Iterable

import numpy as np
import pandas as pd

from nemo.analysis import Ensemble
from nemo.kinetics import kinetics, relaxation_yields


STATE_PATTERN = re.compile(r"([ST])(\d+)", re.IGNORECASE)
SINGLET_TRANSFER_PATTERN = re.compile(r"^S(\d+)~>S(\d+)$", re.IGNORECASE)
THECOLOR = "black"


def _normalize_transition(transition):
    return str(transition).upper().replace(" ", "")


def _transition_initial(transition):
    return _normalize_transition(transition).split(">")[0].rstrip("-~")


def _transition_states(transition):
    return [
        (spin.upper(), int(number))
        for spin, number in STATE_PATTERN.findall(str(transition))
    ]


def _default_state_limits(transitions):
    highest = {"S": 0, "T": 0}
    sources = highest.copy()
    for transition in transitions:
        source = _transition_initial(transition)
        sources[source[0]] = max(sources[source[0]], int(source[1:]))
        for spin, number in _transition_states(transition):
            highest[spin] = max(highest[spin], number)

    return tuple(
        max(sources[spin], highest[spin] - 2 if highest[spin] > 2 else highest[spin])
        for spin in ("S", "T")
    )


def _state_limits(states, transitions):
    if states is None:
        return _default_state_limits(transitions)

    try:
        singlet_limit, triplet_limit = states
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "states must be a tuple of two integers: (max_s, max_t)."
        ) from exc

    limits = []
    for limit in (singlet_limit, triplet_limit):
        if int(limit) != limit:
            raise ValueError("states must be a tuple of two integers: (max_s, max_t).")
        limits.append(int(limit))
    return tuple(limits)


def _within_state_limits(transition, states):
    singlet_limit, triplet_limit = states
    for spin, number in _transition_states(transition):
        if spin == "S" and number > singlet_limit:
            return False
        if spin == "T" and number > triplet_limit:
            return False
    return True


def _has_required_opposite_transition(transition, transitions):
    normalized = _normalize_transition(transition)
    match = SINGLET_TRANSFER_PATTERN.fullmatch(normalized)
    if match is None:
        return True

    initial, final = (int(number) for number in match.groups())
    if final <= initial:
        return True

    return f"S{final}~>S{initial}" in transitions


def _recompute_transition_probabilities(total_rates):
    rates = total_rates["Rate"].astype(float)
    initial_states = total_rates["Transition"].map(_transition_initial)
    total_rate = rates.groupby(initial_states).transform("sum")

    with np.errstate(divide="ignore", invalid="ignore"):
        probabilities = np.where(
            total_rate.to_numpy() != 0,
            100 * rates.to_numpy() / total_rate.to_numpy(),
            0.0,
        )

    total_rates["Prob"] = probabilities
    return total_rates


def compile_rates(dielec, ensembles, ensemble_average=False, states=None):
    """Stack and filter rate tables from Ensemble objects."""
    total_rates = None
    for ensemble in ensembles:
        if ensemble.initial == "S0":
            continue
        rates = ensemble.rate(dielec, ensemble_average=ensemble_average).copy()
        if total_rates is None:
            total_rates = rates
        else:
            total_rates = pd.concat([total_rates, rates], axis=0, ignore_index=True)

    if total_rates is None:
        raise ValueError("At least one excited-state Ensemble object is required.")

    total_rates.rename(columns=lambda column: column.split("(")[0], inplace=True)

    limits = _state_limits(states, total_rates["Transition"])
    total_rates = total_rates[
        total_rates["Transition"].map(
            lambda transition: _within_state_limits(transition, limits)
        )
    ].copy()

    transitions = {
        _normalize_transition(transition)
        for transition in total_rates["Transition"].to_numpy()
    }
    total_rates = total_rates[
        total_rates["Transition"].map(
            lambda transition: _has_required_opposite_transition(transition, transitions)
        )
    ].copy()

    _recompute_transition_probabilities(total_rates)
    total_rates.sort_values(by="Transition", inplace=True)
    total_rates.reset_index(drop=True, inplace=True)
    total_rates.attrs["state_limits"] = limits
    return total_rates


def compute_corrected_yields(df, initial_state="S1"):
    """Compatibility wrapper for the explicit, population-dependent calculation."""
    return relaxation_yields(df, initial_state)


class Molecule:
    """Collection of state-specific Ensemble objects for one molecule."""

    def __init__(self, *ensemble_files, name="", legacy_reorganization=False):
        if (
            len(ensemble_files) == 1
            and not hasattr(ensemble_files[0], "read")
            and isinstance(ensemble_files[0], Iterable)
            and not isinstance(ensemble_files[0], (str, bytes, os.PathLike))
        ):
            ensemble_files = tuple(ensemble_files[0])

        if not ensemble_files:
            raise ValueError("At least one ensemble file is required.")

        self.name = name
        self.ensembles = {}
        for file in ensemble_files:
            ensemble = Ensemble(file, name=name, legacy_reorganization=legacy_reorganization)
            state = self._normalize_state(ensemble.initial)
            if state in self.ensembles:
                raise ValueError(f"Duplicate ensemble for state '{state}'.")
            self.ensembles[state] = ensemble

    @staticmethod
    def _normalize_state(state):
        return str(state).upper()

    @property
    def states(self):
        return tuple(self.ensembles.keys())

    def ensemble(self, state):
        state = self._normalize_state(state)
        try:
            return self.ensembles[state]
        except KeyError as exc:
            available = ", ".join(self.states)
            raise KeyError(
                f"State '{state}' is not available. Available states: {available}."
            ) from exc

    def rates(self, dielec, ensemble_average=False, states=None):
        """Rates and local branching percentages for each retained source.

        Prob = 100 k_ij / sum_j k_ij. Transfer rates compete locally but
        subsequent population transfer and recycling belong to kinetics().
        Default limits reserve two buffer roots per spin where possible,
        always retaining uploaded sources. Override with states=(max_s, max_t).
        """
        return compile_rates(dielec, self.ensembles.values(), ensemble_average, states)

    def kinetics(self, dielec, initial_state, *, ensemble_average=False, states=None,
                 log_start=-12, log_end=1, points=260):
        """Populations (%) and PL (1/s). See attrs for integrated channel yields."""
        table = self.rates(dielec, ensemble_average, states)
        return kinetics(table, self._normalize_state(initial_state),
                        log_start, log_end, points)

    def rate(self, state, dielec, ensemble_average=False):
        return self.ensemble(state).rate(
            dielec,
            ensemble_average=ensemble_average,
        )

    def emission(self, state, dielec, wavelength=False):
        return self.ensemble(state).emission(dielec, wavelength=wavelength)

    def complete_emi(self, state, dielec, ensemble_average=False, wavelength=False):
        return self.ensemble(state).complete_emi(
            dielec,
            ensemble_average=ensemble_average,
            wavelength=wavelength,
        )

    def complete_abs(self, state, dielec, nstates=-1, wavelength=False, extinction=False):
        return self.ensemble(state).complete_abs(
            dielec,
            nstates=nstates,
            wavelength=wavelength,
            extinction=extinction,
        )

    def absorption(self, state, dielec, nstates=-1, wavelength=False, extinction=False):
        return self.ensemble(state).absorption(
            dielec,
            nstates=nstates,
            wavelength=wavelength,
            extinction=extinction,
        )

    def breakdown(self, state, dielec):
        return self.ensemble(state).breakdown(dielec)

    def save(self, state, dielec, mode):
        return self.ensemble(state).save(dielec, mode)

    def emi2wavelength(self, state, emi):
        return self.ensemble(state).emi2wavelength(emi)

    def abs2wavelength(self, state, abs_spec):
        return self.ensemble(state).abs2wavelength(abs_spec)

    def abs2extinction(self, state, abs_spec):
        return self.ensemble(state).abs2extinction(abs_spec)

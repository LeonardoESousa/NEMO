"""Population dynamics and integrated emission after a specified excitation.

A missing excited-state ensemble relaxes instantaneously to the nearest
available lower rank of the same spin. Without such a rank, its population
remains unresolved. Only the kinetic model redirects destinations.
"""
import numpy as np
import pandas as pd
from scipy.linalg import expm


def relaxation_targets(rates):
    """Relax only to an available lower state of the same spin."""
    parsed = rates.Transition.str.extract(r"^([ST]\d+)(->|~>)([ST]\d+)$")
    # A represented state with zero rates is a trap, not a missing ensemble.
    outgoing = set(parsed[0]) - {"S0"}
    missing = (set(parsed[2]) - outgoing) - {"S0"}
    targets = {}
    for state in sorted(missing):
        lower = [s for s in outgoing if s[0] == state[0] and int(s[1:]) < int(state[1:])]
        if lower:
            targets[state] = max(lower, key=lambda s: int(s[1:]))
        # Otherwise leave this state unresolved; do not invent an upward or
        # cross-spin relaxation, a lifetime, or an S0 deactivation rate.
    return targets


def relaxation_yields(rates, initial):
    """Infinite-time channel yields of the same kinetic network.

    Solve integrated state occupancy (equivalently an absorbing Markov chain),
    independent of the plotted time window. Internal rows retain local branching
    percentages; rows ending at S0 contain integrated final channel yields.
    """
    result = rates.copy().reset_index(drop=True)
    if result.empty:
        return result
    parsed = result.Transition.str.extract(r"^([ST]\d+)(->|~>)([ST]\d+)$")
    if parsed.isna().any(axis=None):
        raise ValueError("Unrecognized transition label.")
    targets = relaxation_targets(result)
    values = result.Rate.to_numpy(float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("Yields require finite, nonnegative rates.")
    source = parsed[0].to_numpy()
    destination = parsed[2].map(lambda s: targets.get(s, s)).to_numpy()
    totals = result.Rate.groupby(parsed[0]).transform("sum").to_numpy()
    branching = np.divide(values, totals, out=np.zeros_like(values), where=totals > 0)
    result["Prob"] = 100 * branching
    initial = targets.get(initial, initial)
    reachable = {initial}
    while True:
        new = {d for s, d, k in zip(source, destination, values) if s in reachable and k > 0 and d != "S0"}
        if new <= reachable:
            break
        reachable |= new
    outgoing = set(source[values > 0])
    unresolved = reachable - outgoing
    states = sorted(reachable & outgoing)
    index = {s: i for i, s in enumerate(states)}
    q = np.zeros((len(states), len(states)))
    for s, d, p in zip(source, destination, branching):
        if s in index and d in index:
            q[index[s], index[d]] += p
    p0 = np.zeros(len(states))
    if initial not in index:
        raise ValueError("Initial state has no available outgoing rates.")
    p0[index[initial]] = 1
    try:
        visits = np.linalg.solve(np.eye(len(states))-q.T, p0)
    except np.linalg.LinAlgError as exc:
        raise ValueError("The reachable kinetic network has no complete decay path to S0.") from exc
    terminal = parsed[2].eq("S0").to_numpy()
    final = np.array([visits[index[s]]*p if s in index else 0. for s,p in zip(source,branching)])
    unresolved_yields = {s: float(final[destination == s].sum()*100) for s in unresolved}
    if not np.isclose(final[terminal].sum() + sum(unresolved_yields.values())/100, 1., rtol=1e-6, atol=1e-9):
        raise ValueError("Integrated decay yields do not sum to 100%; check missing decay channels.")
    result.loc[terminal, "Prob"] = 100*np.maximum(final[terminal], 0)
    result.attrs["unresolved_yields_percent"] = unresolved_yields
    return result


def kinetics(rates, initial, log_start=-12, log_end=1, points=260):
    """Integrate until 99.9999% reaches S0 or an unresolved missing ensemble.

    A small absorbing-state matrix handles every terminal channel separately.
    Stochastic scaling/squaring keeps very stiff recycling networks stable;
    cost is bounded by the sample count and at most 1024 matrix squarings.
    The requested time window changes sampling, never final channel yields.
    """
    if rates.empty:
        raise ValueError("No transitions remain within the selected state limits.")
    rates = rates.reset_index(drop=True)
    corrected = relaxation_yields(rates, initial)
    parsed = rates.Transition.str.extract(r"^([ST]\d+)(->|~>)([ST]\d+)$")
    states = sorted(set(parsed[0]) | set(parsed[2]) | {"S0"})
    if initial not in states:
        raise ValueError("Initial state is absent from the rate network.")
    targets = relaxation_targets(rates)
    terminal = parsed[2].eq("S0").to_numpy()
    terminal_rows = np.flatnonzero(terminal)
    excited = [s for s in states if s != "S0"]
    index = {s: i for i, s in enumerate(excited)}
    size = len(excited) + len(terminal_rows)
    matrix = np.zeros((size, size))
    radiative = np.zeros(len(excited))
    sinks = {row: len(excited)+i for i, row in enumerate(terminal_rows)}
    for row, (source, kind, dest) in enumerate(parsed.itertuples(index=False, name=None)):
        rate = float(rates.Rate.iloc[row])
        i = index[source]
        j = sinks[row] if terminal[row] else index[targets.get(dest, dest)]
        matrix[i, i] -= rate
        matrix[j, i] += rate
        if kind == "->" and dest == "S0":
            radiative[i] += rate
    active = np.flatnonzero(-np.diag(matrix)[:len(excited)] > 0)
    scale = float(np.max(-np.diag(matrix)))
    if scale <= 0:
        raise ValueError("The kinetic network has no decay to S0.")
    scaled = matrix / scale
    p0 = np.zeros(size)
    p0[index[targets.get(initial, initial)]] = 1.

    def population(time):
        # exp(scaled * step) has a moderate norm, even for extreme stiffness.
        log_step = np.log2(time) + np.log2(scale)
        squarings = max(0, int(np.ceil(log_step)))
        if squarings > 1024:
            raise ValueError("Kinetic timescales exceed numerical limits.")
        propagator = expm(scaled * 2.**(log_step-squarings))
        propagator = np.maximum(propagator, 0.)
        propagator /= propagator.sum(axis=0)
        for _ in range(squarings):
            propagator = propagator @ propagator
            # Only remove floating-point column-sum drift, preserving the
            # relative excited populations and each cumulative channel flux.
            propagator /= propagator.sum(axis=0)
        return propagator @ p0

    # Search by decades, starting at the fastest timescale. No ODE stepping
    # across trillions of fast recycling events, nor an arbitrary 1 s endpoint.
    horizon = 1. / scale
    for _ in range(310):
        final = population(horizon)
        if final[active].sum() <= 1e-6:
            break
        horizon *= 10.
        if not np.isfinite(horizon):
            raise ValueError("Kinetics cannot reach S0 within numerical timescales.")
    else:
        raise ValueError("Kinetics failed to reach 99.9999% S0 within its work limit.")
    exact = corrected.loc[terminal, "Prob"].to_numpy()/100
    if not np.allclose(final[len(excited):], exact, rtol=1e-5, atol=2e-6):
        raise ValueError("Integrated kinetic fluxes disagree with the final-yield solution.")
    end = np.log10(horizon)
    start = min(float(log_start), end-8)
    end = max(end, float(log_end))
    t = np.r_[0., np.logspace(start, end, min(600, max(40, int(points))))]
    populations = np.array([p0] + [population(time) for time in t[1:]])
    frame = pd.DataFrame(0., index=np.arange(len(t)), columns=states)
    frame[excited] = populations[:, :len(excited)] * 100
    frame["S0"] = populations[:, len(excited):].sum(axis=1) * 100
    frame.insert(0, "Time (s)", t)
    frame["PL (s⁻¹)"] = populations[:, :len(excited)] @ radiative
    # Use infinite-time yields for reporting, independently of plot sampling.
    frame.attrs["terminal_yields_percent"] = exact * 100
    frame.attrs["channel_yields_percent"] = dict(zip(rates.Transition[terminal], exact * 100))
    frame.attrs["relaxation_targets"] = targets
    frame.attrs["terminal_rows"] = terminal_rows
    frame.attrs["ground_percent"] = float(frame.S0.iloc[-1])
    frame.attrs["convergence_time"] = float(horizon)
    frame.attrs["unresolved_yields_percent"] = corrected.attrs["unresolved_yields_percent"]
    for state, expected in corrected.attrs.get("unresolved_yields_percent", {}).items():
        if not np.isclose(frame[state].iloc[-1], expected, rtol=1e-5, atol=2e-4):
            raise ValueError("Unresolved population disagrees with integrated yields.")
    return frame

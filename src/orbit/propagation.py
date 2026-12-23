import numpy as np
from scipy.integrate import solve_ivp

from . import constants, initial_conditions
from .rk4_integrator import rk4_step
from .anomalies import (
    initial_mean_anomaly,
    mean_motion,
    eccentric_anomaly,
    true_anomaly,
)
from .orbit import distance, speed, PQW_to_ECI_transformation, two_body_ode


def _validate_orbit(a, e, mu):
    if a <= 0 or not (0 <= e < 1) or mu <= 0:
        raise ValueError("Expected a > 0, 0 <= e < 1, and mu > 0")


def _initial_state(a, e, mu, initial_true_anomaly, inc, raan, argp):
    r, v = PQW_to_ECI_transformation(
        initial_true_anomaly, a=a, e=e, mu=mu, inc=inc, raan=raan, argp=argp
    )
    return np.concatenate((r, v))


def _state_result(time, state):
    position = state[:3].copy()
    velocity = state[3:].copy()
    return {
        "time": time,
        "r_eci": position,
        "v_eci": velocity,
        "distance": np.linalg.norm(position),
        "speed": np.linalg.norm(velocity),
    }


def propagate_kepl(
    time_values,
    a_value=initial_conditions.a,
    e_value=initial_conditions.e,
    mu_value=constants.mu,
    initial_true_anomaly=initial_conditions.f0,
    inc=initial_conditions.inc,
    raan=initial_conditions.raan,
    argp=initial_conditions.argp,
):
    """Propagate at elapsed times in seconds; use meters and radians as inputs.

    Each result includes scalar distance/speed and ECI vectors in meters and m/s.
    The initial true anomaly specifies the position at time zero.
    """
    # Short names match the symbols used in the orbital equations.
    a, e, mu = a_value, e_value, mu_value
    _validate_orbit(a, e, mu)

    # These values are the same for every time in this orbit.
    starting_mean_anomaly = initial_mean_anomaly(e, initial_true_anomaly)
    angular_rate = mean_motion(a, mu)

    results = []
    for time_value in time_values:
        # Only the mean anomaly M increases at a constant rate.
        M = starting_mean_anomaly + angular_rate * time_value
        E = eccentric_anomaly(M, e)
        f = true_anomaly(E, e)
        radius = distance(a, f, e)
        orbital_speed = speed(radius, a, mu)
        r_eci, v_eci = PQW_to_ECI_transformation(
            f,
            a=a,
            e=e,
            mu=mu,
            inc=inc,
            raan=raan,
            argp=argp,
        )
        results.append(
            {
                "time": time_value,
                "mean_anomaly": M,
                "eccentric_anomaly": E,
                "true_anomaly": f,
                "distance": radius,
                "speed": orbital_speed,
                "r_eci": r_eci,
                "v_eci": v_eci,
            }
        )
    return results


def propagate_rk45(
    time_values,
    a_value=initial_conditions.a,
    e_value=initial_conditions.e,
    mu_value=constants.mu,
    initial_true_anomaly=initial_conditions.f0,
    inc=initial_conditions.inc,
    raan=initial_conditions.raan,
    argp=initial_conditions.argp,
    max_step=np.inf,
    include_j2=False,
    rtol=1e-10,
    atol=1e-8,
    *,
    return_states=False,
):
    """Propagate in ECI with SciPy's adaptive RK45 solver.

    Requested times must be finite, nonnegative, and strictly increasing.
    These are output times; SciPy chooses its own internal integration steps.
    Set include_j2=True to include Earth's J2 perturbation.
    Positions are meters and velocities are m/s.
    rtol and atol are positive scalar error tolerances for SciPy.
    Set return_states=True to return an array of position and velocity states.
    """
    a, e, mu = a_value, e_value, mu_value
    _validate_orbit(a, e, mu)
    if np.isnan(max_step) or max_step <= 0:
        raise ValueError("max_step must be positive")
    for name, value in [("rtol", rtol), ("atol", atol)]:
        if not np.isscalar(value):
            raise ValueError(f"{name} must be a finite positive scalar")
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be a finite positive scalar")

    times = np.asarray(time_values, dtype=float)
    if times.ndim != 1:
        raise ValueError("Times must be a one-dimensional list")
    if len(times) == 0:
        return np.empty((0, 6)) if return_states else []
    for index, time in enumerate(times):
        if not np.isfinite(time) or time < 0:
            raise ValueError("Times must be finite and nonnegative")
        if index > 0 and time <= times[index - 1]:
            raise ValueError("Times must be strictly increasing")

    state = _initial_state(a, e, mu, initial_true_anomaly, inc, raan, argp)

    def derivatives(t, state):
        return two_body_ode(t, state, mu=mu, include_j2=include_j2)

    # A request for just t=0 needs no integration.
    if times[-1] == 0:
        states = [state]
    else:
        solution = solve_ivp(
            derivatives,
            (0, times[-1]),
            state,
            method="RK45",
            max_step=max_step,
            t_eval=times,
            rtol=rtol,
            atol=atol,
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        # SciPy stores one state per column; transpose to loop over states.
        states = solution.y.T

    if return_states:
        return np.asarray(states)
    return [_state_result(t, state) for t, state in zip(times, states)]


def propagate_rk4(
    time_values,
    a_value=initial_conditions.a,
    e_value=initial_conditions.e,
    mu_value=constants.mu,
    initial_true_anomaly=initial_conditions.f0,
    inc=initial_conditions.inc,
    raan=initial_conditions.raan,
    argp=initial_conditions.argp,
    include_j2=False,
):
    """Propagate in ECI using one RK4 step per requested time interval.

    Times must be nonnegative and increasing (repeated times are allowed).
    Use small intervals for accuracy. Set include_j2=True to include Earth's
    J2 perturbation. Positions are meters, velocities m/s.
    """
    a, e, mu = a_value, e_value, mu_value
    _validate_orbit(a, e, mu)

    state = _initial_state(a, e, mu, initial_true_anomaly, inc, raan, argp)

    def derivatives(t, state):
        return two_body_ode(t, state, mu=mu, include_j2=include_j2)

    t = 0
    results = []
    for next_time in time_values:
        if not np.isfinite(next_time) or next_time < t:
            raise ValueError("Times must be finite, nonnegative, and increasing")
        dt = next_time - t
        state = rk4_step(derivatives, t, state, dt)
        t = next_time
        results.append(_state_result(t, state))
    return results

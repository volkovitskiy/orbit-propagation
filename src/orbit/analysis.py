"""Calculations used by the validation and plotting examples."""

import numpy as np

from . import constants
from .elements import orbital_elements_from_state


def conservation_errors(results, mu=constants.mu):
    """Return signed relative energy error and absolute relative h error."""
    energies = []
    angular_momenta = []
    for result in results:
        r = result["r_eci"]
        v = result["v_eci"]
        energies.append(np.dot(v, v) / 2 - mu / np.linalg.norm(r))
        angular_momenta.append(np.linalg.norm(np.cross(r, v)))

    energies = np.array(energies)
    angular_momenta = np.array(angular_momenta)
    energy_errors = (energies - energies[0]) / abs(energies[0])
    momentum_errors = abs(angular_momenta - angular_momenta[0]) / angular_momenta[0]
    return energy_errors, momentum_errors


def element_history(results, mu=constants.mu):
    """Recover orbital elements from every numerical state."""
    history = {"a": [], "e": [], "inc": [], "raan": [], "argp": []}
    for result in results:
        elements = orbital_elements_from_state(result["r_eci"], result["v_eci"], mu=mu)
        for name in history:
            history[name].append(elements[name])
    for name in history:
        history[name] = np.array(history[name])
    # Prevent artificial angle jumps at the 0/360 degree boundary.
    for name in ["raan", "argp"]:
        angles = history[name]
        defined = np.isfinite(angles)
        # Unwrap only valid angles so an initial NaN cannot hide later values.
        valid_angles = angles[defined]
        angles[defined] = np.unwrap(valid_angles)
    return history


def calculate_errors(results, times, reference_positions, reference_velocities):
    """Calculate vector differences at matching times, in meters and m/s."""
    if len(results) != len(times):
        raise ValueError("Numerical results must match the reference times")
    position_errors = np.empty(len(times))
    velocity_errors = np.empty(len(times))
    for index, result in enumerate(results):
        if result["time"] != times[index]:
            raise ValueError("Numerical results must match the reference times")
        position_errors[index] = np.linalg.norm(
            result["r_eci"] - reference_positions[index]
        )
        velocity_errors[index] = np.linalg.norm(
            result["v_eci"] - reference_velocities[index]
        )
    return position_errors, velocity_errors



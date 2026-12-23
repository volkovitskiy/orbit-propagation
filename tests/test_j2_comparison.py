import numpy as np
import pytest


from examples.compare_propagation import main
from orbit.analysis import calculate_errors


def test_comparison_calculates_vector_norms_and_keeps_zero_errors():
    results = [
        {"time": 0, "r_eci": np.zeros(3), "v_eci": np.zeros(3)},
        {"time": 10, "r_eci": np.array([3, 4, 0]), "v_eci": np.array([0, 0, 2])},
    ]
    position_errors, velocity_errors = calculate_errors(
        results, [0, 10], np.zeros((2, 3)), np.zeros((2, 3))
    )
    np.testing.assert_allclose(position_errors, [0, 5])
    np.testing.assert_allclose(velocity_errors, [0, 2])


@pytest.mark.parametrize("times", [[0, 10], [10]])
def test_comparison_rejects_mismatched_times(times):
    results = [{"time": 0, "r_eci": np.zeros(3), "v_eci": np.zeros(3)}]
    with pytest.raises(ValueError, match="times"):
        calculate_errors(
            results, times, np.zeros((len(times), 3)), np.zeros((len(times), 3))
        )


def test_short_comparison_saves_three_figures(tmp_path):
    import matplotlib.pyplot as plt

    try:
        main(
            number_of_orbits=0.05,
            step_sizes=[10, 30],
            include_j2=True,
            show=False,
            output_dir=tmp_path,
        )
        assert (tmp_path / "rk4_j2_comparison.png").is_file()
        assert (tmp_path / "rk45_j2_comparison.png").is_file()
        assert (tmp_path / "conservation_errors.png").is_file()
    finally:
        plt.close("all")

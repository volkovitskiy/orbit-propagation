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


def test_short_comparison_runs_both_models_and_shares_scales_by_quantity(tmp_path):
    import matplotlib.pyplot as plt

    # Save real plots in pytest's temporary directory.
    try:
        figures = main(
            number_of_orbits=0.05,
            step_sizes=[10, 30],
            include_j2=True,
            show=False,
            output_dir=tmp_path,
        )
        assert (tmp_path / "rk4_j2_comparison.png").is_file()
        assert (tmp_path / "rk45_j2_comparison.png").is_file()
        assert len(figures) == 2
        for method, figure in zip(["RK4", "RK45"], figures):
            assert method in figure._suptitle.get_text()
            assert len(figure.axes) == 4
            for axis in figure.axes:
                assert axis.get_yscale() == "log"
                assert axis.get_autoscaley_on()
                assert len(axis.lines) == 2  # One model, two step sizes.
                assert [line.get_label() for line in axis.lines] == [
                    "dt = 10 s",
                    "dt = 30 s",
                ]
            assert [axis.get_title() for axis in figure.axes] == [
                "Without J2: position",
                "Without J2: velocity",
                "With J2: position",
                "With J2: velocity",
            ]
            for column in range(2):
                assert (
                    figure.axes[column]
                    .get_shared_y_axes()
                    .joined(figure.axes[column], figure.axes[column + 2])
                )
        rk4_axes, rk45_axes = figures[0].axes, figures[1].axes
        for column in range(2):
            assert (
                rk4_axes[column]
                .get_shared_y_axes()
                .joined(rk4_axes[column], rk45_axes[column])
            )
            assert rk4_axes[column].get_ylim() == pytest.approx(
                rk45_axes[column].get_ylim()
            )
        assert not rk4_axes[0].get_shared_y_axes().joined(rk4_axes[0], rk4_axes[1])
    finally:
        plt.close("all")

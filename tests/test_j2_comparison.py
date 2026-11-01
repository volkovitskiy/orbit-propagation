import runpy
from pathlib import Path

import numpy as np
import pytest


script = runpy.run_path(str(Path(__file__).parent.parent / "examples" / "compare_j2_propagation.py"))
calculate_errors = script["calculate_errors"]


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
        calculate_errors(results, times, np.zeros((len(times), 3)), np.zeros((len(times), 3)))


def test_short_comparison_runs_both_models_and_shares_scales_by_quantity(monkeypatch):
    import matplotlib.pyplot as plt
    from matplotlib.figure import Figure

    main = script["main"]
    settings = main.__globals__
    monkeypatch.setitem(settings, "NUMBER_OF_ORBITS", 0.05)
    monkeypatch.setitem(settings, "TIME_STEPS", [10, 30])
    calls = []
    for name in ["propagate_rk4", "propagate_rk45"]:
        original = settings[name]

        def record_call(*args, original=original, name=name, **kwargs):
            calls.append((name, kwargs.get("include_j2", False)))
            return original(*args, **kwargs)

        monkeypatch.setitem(settings, name, record_call)
    monkeypatch.setattr(plt, "show", lambda: None)
    monkeypatch.setattr(Figure, "savefig", lambda *args, **kwargs: None)
    try:
        main()
        assert ("propagate_rk4", False) in calls
        assert ("propagate_rk4", True) in calls
        assert ("propagate_rk45", False) in calls
        assert ("propagate_rk45", True) in calls
        figures = [plt.figure(number) for number in plt.get_fignums()]
        assert len(figures) == 2
        for method, figure in zip(["RK4", "RK45"], figures):
            assert method in figure._suptitle.get_text()
            assert len(figure.axes) == 4
            for axis in figure.axes:
                assert axis.get_yscale() == "log"
                assert axis.get_autoscaley_on()
                assert len(axis.lines) == 2  # One model, two step sizes.
                assert [line.get_label() for line in axis.lines] == ["dt = 10 s", "dt = 30 s"]
            assert [axis.get_title() for axis in figure.axes] == [
                "Without J2: position", "Without J2: velocity",
                "With J2: position", "With J2: velocity",
            ]
            for column in range(2):
                assert figure.axes[column].get_shared_y_axes().joined(
                    figure.axes[column], figure.axes[column + 2]
                )
        rk4_axes, rk45_axes = figures[0].axes, figures[1].axes
        for column in range(2):
            assert rk4_axes[column].get_shared_y_axes().joined(rk4_axes[column], rk45_axes[column])
            assert rk4_axes[column].get_ylim() == pytest.approx(rk45_axes[column].get_ylim())
        assert not rk4_axes[0].get_shared_y_axes().joined(rk4_axes[0], rk4_axes[1])
    finally:
        plt.close("all")

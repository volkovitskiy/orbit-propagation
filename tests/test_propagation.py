import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from orbit import propagate


def test_propagate_returns_one_result_per_time_step():
    steps = [60, 120]

    results = propagate(steps)

    assert len(results) == 2
    assert all(result["time"] == step for result, step in zip(results, steps))
    assert all("mean_anomaly" in result for result in results)
    assert all("distance" in result for result in results)

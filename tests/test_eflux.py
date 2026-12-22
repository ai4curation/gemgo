"""E-Flux bounds, on the toy model's R2 (rule g3)."""

import pytest

from gemgo.cobra import apply_eflux_bounds, toy_model

INF = float("inf")


@pytest.mark.parametrize(
    "bounds,level,expected",
    [
        ((-20, 20), 0.5, (-10, 10)),
        ((3, 20), 1.0, (3, 20)),
        ((3, 20), 0.5, (1.5, 10)),
        ((-20, -3), 0.5, (-10, -1.5)),
        ((-INF, INF), 0.5, (-INF, INF)),
        ((-INF, INF), 0.0, (0, 0)),
    ],
)
def test_both_bounds_are_scaled(
    bounds: tuple[float, float], level: float, expected: tuple[float, float]
) -> None:
    """A required minimum flux is scaled too, not dropped."""
    model = toy_model()
    r2 = model.reactions.get_by_id("R2")
    r2.bounds = bounds
    apply_eflux_bounds(model, {"g1": 1.0, "g2": 0.0, "g3": level})
    assert r2.bounds == expected

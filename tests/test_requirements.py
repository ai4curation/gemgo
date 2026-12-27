"""Dietary requirement checks and the requirement files."""

from pathlib import Path

import pytest
import yaml
from typer.testing import CliRunner

from gemgo import requirements
from gemgo.cli import app
from gemgo.cobra import toy_model

SCHEMA = Path(__file__).parents[1] / "src/gemgo/schema/requirements.yaml"
FILES = sorted(
    (Path(__file__).parents[1] / "src/gemgo/data/requirements").glob("*.yaml")
)


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_requirement_file_validates(path: Path) -> None:
    from linkml.validator import validate

    report = validate(yaml.safe_load(path.read_text()), str(SCHEMA), "RequirementSet")
    assert not report.results, [r.message for r in report.results]


@pytest.mark.parametrize("path", FILES, ids=lambda p: p.stem)
def test_each_component_has_one_requirement(path: Path) -> None:
    requirements.expected_calls(yaml.safe_load(path.read_text())["requirements"])


def toy_with_diet() -> tuple:
    """Toy model whose growth needs A; D is a second, unneeded nutrient."""
    import cobra

    m = toy_model()
    d = cobra.Metabolite("D", name="D", compartment="c")
    up = cobra.Reaction("EX_D", lower_bound=-10, upper_bound=0)
    up.add_metabolites({d: -1})  # written as export: uptake is the reverse
    sink = cobra.Reaction("D_sink", lower_bound=0, upper_bound=1000)
    sink.add_metabolites({d: -1})
    m.add_reactions([up, sink])
    for x in "ABC":
        m.metabolites.get_by_id(x).name = x
    diet = [
        requirements.DietItem("A", "A", False),
        requirements.DietItem("D", "D", False),
    ]
    return m, diet


def test_dropout_calls_follow_uptake_direction() -> None:
    m, diet = toy_with_diet()
    res = requirements.dropout_calls(m, diet, bulk=set())
    assert res["growth"] == pytest.approx(1.0)  # uptake limited to 1
    assert res["calls"] == {"A": "lethal", "D": "normal"}


def test_score_against_expected() -> None:
    m, diet = toy_with_diet()
    calls = requirements.dropout_calls(m, diet, bulk=set())["calls"]
    assert requirements.score(calls, {"A": True, "D": True}) == {
        "agree": 1,
        "disagree": 1,
        "wrongly_dispensable": ["D"],
        "wrongly_required": [],
    }


def test_unknown_diet_metabolite_raises() -> None:
    m, diet = toy_with_diet()
    with pytest.raises(ValueError, match="no exchange"):
        requirements.grow_on(m, [*diet, requirements.DietItem("Z", "Z", False)], set())


def test_cli_rejects_unknown_model(tmp_path: Path) -> None:
    result = CliRunner().invoke(
        app, ["requirements", "--model", "nope", "--out-dir", str(tmp_path)]
    )
    assert result.exit_code != 0
    assert "no requirements setup" in result.output

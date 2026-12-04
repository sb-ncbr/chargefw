"""Coordination bonds in the split-charge methods, with parameter sets that opt in."""

import json
from pathlib import Path
from typing import Any

import chargefw


def atom_key(element: str) -> dict[str, str]:
    return {"element": element, "classifier": "plain", "type": "*"}


def bond(first: str, second: str, kappa: float, classifier: str = "plain") -> dict[str, Any]:
    return {
        "key": {
            "atoms": [atom_key(first), atom_key(second)],
            "bond": {"classifier": classifier, "type": "*"},
        },
        "values": [kappa],
    }


def delre_set(path: Path, bonds: list[dict[str, Any]]) -> chargefw.ParameterSet:
    document = {
        "metadata": {"id": path.stem, "method": "delre", "name": "Test"},
        "atom": {
            "names": ["delta"],
            "data": [{"key": atom_key(element), "values": [0.5]} for element in ("H", "O")],
        },
        "bond": {"names": ["eps", "gammaA", "gammaB"], "data": bonds},
    }
    path.write_text(json.dumps(document))
    return chargefw.read_parameter_set(path)


def test_methods_without_coordination_bonds_reject_sets_with_entries(tmp_path: Path) -> None:
    # The same Del Re set calculates water, and stops once it has a coordination entry.
    water = chargefw.Molecule(
        [8, 1, 1],
        bonds=[[0, 1, 1], [0, 2, 1]],
        coordinates=[[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]],
    )
    entry = {**bond("H", "O", 0.0), "values": [0.1, 0.2, 0.3]}
    ordinary = delre_set(tmp_path / "ordinary.json", [entry])
    assert chargefw.assess(water, method="delre", parameter_set=ordinary).default_plan is not None

    coordination = {**bond("O", "Zn", 0.0, "coordination"), "values": [0.1, 0.2, 0.3]}
    opted_in = delre_set(tmp_path / "opted-in.json", [entry, coordination])
    assessment = chargefw.assess(water, method="delre", parameter_set=opted_in)
    assert assessment.default_plan is None
    issues = [issue for rejection in assessment.rejections for issue in rejection.issues]
    assert [str(issue.kind) for issue in issues] == ["unknown_parameters"]
    assert "coordination" in issues[0].message

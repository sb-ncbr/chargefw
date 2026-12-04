"""Coordination bonds in the split-charge methods, with parameter sets that opt in."""

import itertools
import json
from pathlib import Path
from typing import Any, cast

import chargefw
import chargefw.io
import jsonschema
import numpy as np
import pytest
from chargefw.parameterization import Evaluator, fit, make_parameter_template

CIF_FIXTURES = Path(__file__).parents[1] / "fixtures" / "synthetic" / "cif"
SCHEMAS = Path(__file__).parents[2] / "schemas"

ATOM_VALUES = {
    "H": [2.0, 6.0, 0.6, 0.0],
    "O": [3.5, 5.0, 0.7, 0.0],
    "F": [4.0, 7.0, 0.6, 0.0],
    "Zn": [1.0, 3.0, 0.9, 0.0],
}
# Full execution, and cutoff and cover with the smallest radius, which cuts through a zinc complex
# whose oxygens are 6 Å from the zinc.
EXECUTIONS: tuple[dict[str, Any], ...] = (
    {"execution": "full"},
    {"execution": "cutoff", "radius": 8.0},
    {"execution": "cover", "radius": 8.0},
)
REDUCED = ("cutoff", "cover")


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


def parameter_set(
    path: Path,
    method: str,
    bonds: list[dict[str, Any]],
    elements: tuple[str, ...] = ("H", "O", "Zn"),
) -> chargefw.ParameterSet:
    names = ["electronegativity", "hardness", "width"]
    if method == "sqeqp":
        names.append("q0")
    if method == "eem":
        names = ["A", "B"]
    width = len(names)
    document: dict[str, Any] = {
        "metadata": {"id": f"coordination-{method}-{len(bonds)}", "method": method, "name": "Test"},
        "atom": {
            "names": names,
            "data": [
                {"key": atom_key(element), "values": ATOM_VALUES[element][:width]}
                for element in elements
            ],
        },
    }
    if method == "eem":
        document["common"] = {"names": ["kappa"], "values": [0.5]}
    if bonds:
        document["bond"] = {"names": ["kappa"], "data": bonds}
    path.write_text(json.dumps(document))
    return chargefw.read_parameter_set(path)


def hydrated_zinc(
    *,
    as_bonds: bool,
    waters: int = 4,
    zinc_charge: int = 2,
    hydroxides: int = 0,
    distance: float = 2.05,
    fluoride: bool = False,
) -> chargefw.Molecule:
    """A zinc ion with water or hydroxide oxygens around it, the Zn-O links as either kind.

    With ``fluoride``, a fluoride ion is next to the zinc, joined to it by a coordination bond only
    when the Zn-O links are coordination bonds.
    """

    directions = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
    coordinates: list[Any] = [np.zeros(3)]
    numbers, formal, bonds, oxygens = [30], [zinc_charge], [], []
    for index, direction in enumerate(directions[:waters]):
        oxygen = distance * direction
        side = np.cross(direction, [0, 0, 1] if abs(direction[2]) < 0.9 else [1, 0, 0])
        side /= np.linalg.norm(side)
        oxygens.append(len(numbers))
        hydroxide = index < hydroxides
        coordinates.append(oxygen)
        numbers.append(8)
        formal.append(-1 if hydroxide else 0)
        for sign in (1,) if hydroxide else (1, -1):
            angle = np.radians(52)
            coordinates.append(
                oxygen + 0.96 * (np.cos(angle) * direction + sign * np.sin(angle) * side)
            )
            bonds.append([oxygens[-1], len(numbers), 1])
            numbers.append(1)
            formal.append(0)
    links = [[0, oxygen] for oxygen in oxygens]
    fluoride_link = []
    if fluoride:
        fluoride_link = [[0, len(numbers)]]
        coordinates.append(np.array([-2.0, 0.0, 0.0]))
        numbers.append(9)
        formal.append(-1)
    return chargefw.Molecule(
        numbers,
        formal_charges=formal,
        bonds=bonds + [[*link, 1] for link in links] if as_bonds else bonds,
        coordination_bonds=None if as_bonds else links + fluoride_link,
        coordinates=np.array(coordinates),
    )


def values(result: chargefw.CalculationResult) -> Any:
    return np.asarray(result.assignments[0].values, dtype=np.float64)


@pytest.mark.parametrize("method", ["sqeqp", "sqeq0"])
def test_coordination_bonds_move_charge_as_bonds_do(tmp_path: Path, method: str) -> None:
    ordinary = parameter_set(
        tmp_path / "o.json", method, [bond("H", "O", 1.0), bond("O", "Zn", 0.5)]
    )
    coordinated = parameter_set(
        tmp_path / "c.json",
        method,
        [bond("H", "O", 1.0), bond("O", "Zn", 0.5, "coordination")],
    )
    as_bonds = chargefw.calculate(
        hydrated_zinc(as_bonds=True), method=method, parameter_set=ordinary, execution="full"
    )
    as_links = chargefw.calculate(
        hydrated_zinc(as_bonds=False), method=method, parameter_set=coordinated, execution="full"
    )
    assert values(as_links).tobytes() == values(as_bonds).tobytes()
    assert values(as_links)[0] != 2.0
    assert values(as_links).sum() == pytest.approx(2.0)

    plan = as_links.plan
    assert plan is not None
    assert [record.use for record in plan.coordination_bonds] == ["used"] * 4
    assert {record.kappa for record in plan.coordination_bonds} == {0.5}
    assert {record.parameter_entry_index for record in plan.coordination_bonds} == {1}
    assert plan.coordination_bonds[0] == chargefw.CoordinationBondRecord(
        molecule_index=0, atom_indices=(0, 1), use="used", parameter_entry_index=1, kappa=0.5
    )


def test_sets_without_a_matching_entry_leave_the_ion_alone(tmp_path: Path) -> None:
    molecule = hydrated_zinc(as_bonds=False)
    plain = parameter_set(tmp_path / "plain.json", "sqeqp", [bond("H", "O", 1.0)])
    result = chargefw.calculate(molecule, method="sqeqp", parameter_set=plain, execution="full")
    assert values(result)[0] == 2.0
    assert result.plan is not None and result.plan.coordination_bonds == ()

    # The coordination bonds change no charge at all: the same atoms, bonds, and coordinates without
    # them give the same bits, for each split-charge method and execution.
    # Plain SQE needs neutral parts, so there the zinc has no formal charge.
    for method, execution in itertools.product(("sqeqp", "sqeq0", "sqe"), EXECUTIONS):
        wide = hydrated_zinc(as_bonds=False, distance=6.0, zinc_charge=0 if method == "sqe" else 2)
        ordinary = parameter_set(tmp_path / f"{method}.json", method, [bond("H", "O", 1.0)])
        with_links, without_links = (
            chargefw.calculate(
                chargefw.Molecule(
                    wide.atomic_numbers,
                    formal_charges=wide.formal_charges,
                    bonds=wide.bonds,
                    coordination_bonds=links,
                    coordinates=wide.coordinates[0],
                ),
                method=method,
                parameter_set=ordinary,
                **execution,
            )
            for links in (wide.coordination_bonds, None)
        )
        assert values(with_links).tobytes() == values(without_links).tobytes()

    # A set with coordination entries for other pairs leaves the links out too.
    other = parameter_set(
        tmp_path / "other.json",
        "sqeqp",
        [bond("H", "O", 1.0), bond("H", "Zn", 1.0, "coordination")],
    )
    result = chargefw.calculate(molecule, method="sqeqp", parameter_set=other, execution="full")
    assert values(result)[0] == 2.0
    assert result.plan is not None
    assert {record.use for record in result.plan.coordination_bonds} == {"no_entry"}
    assert {record.kappa for record in result.plan.coordination_bonds} == {None}


def test_sqe_neutrality_follows_the_matched_coordination_bonds(tmp_path: Path) -> None:
    # Zn2+ with two hydroxides is neutral only as one part.
    molecule = hydrated_zinc(as_bonds=False, waters=2, hydroxides=2)
    linked = parameter_set(
        tmp_path / "linked.json", "sqe", [bond("H", "O", 1.0), bond("O", "Zn", 0.5, "coordination")]
    )
    result = chargefw.calculate(molecule, method="sqe", parameter_set=linked, execution="full")
    assert values(result).sum() == pytest.approx(0.0)
    assert values(result)[0] < 2.0

    unlinked = parameter_set(tmp_path / "unlinked.json", "sqe", [bond("H", "O", 1.0)])
    assessment = chargefw.assess(molecule, method="sqe", parameter_set=unlinked, execution="full")
    assert assessment.default_plan is None
    unlinked_other = parameter_set(
        tmp_path / "other.json", "sqe", [bond("H", "O", 1.0), bond("H", "Zn", 1.0, "coordination")]
    )
    assessment = chargefw.assess(
        molecule, method="sqe", parameter_set=unlinked_other, execution="full"
    )
    assert assessment.default_plan is None


def test_a_molecule_joined_only_by_coordination_bonds(tmp_path: Path) -> None:
    # Zinc with two bare oxygens: no ordinary bond at all.
    molecule = chargefw.Molecule(
        [30, 8, 8],
        formal_charges=[2, -1, -1],
        coordination_bonds=[[0, 1], [0, 2]],
        coordinates=[[0, 0, 0], [2.0, 0, 0], [-2.0, 0, 0]],
    )
    elements = ("O", "Zn")
    linked = parameter_set(
        tmp_path / "linked.json", "sqeqp", [bond("O", "Zn", 0.5, "coordination")], elements
    )
    result = chargefw.calculate(molecule, method="sqeqp", parameter_set=linked, execution="full")
    assert values(result)[0] < 2.0
    assert values(result).sum() == pytest.approx(0.0)
    for execution in ("cutoff", "cover"):
        reduced = chargefw.calculate(
            molecule, method="sqeqp", parameter_set=linked, execution=execution, radius=12.0
        )
        np.testing.assert_allclose(values(reduced), values(result), rtol=0.0, atol=1e-10)

    # The estimate counts the links as it counts the same links given as bonds.
    as_bonds = chargefw.Molecule(
        molecule.atomic_numbers,
        formal_charges=molecule.formal_charges,
        bonds=[[0, 1, 1], [0, 2, 1]],
        coordinates=molecule.coordinates[0],
    )
    ordinary = parameter_set(tmp_path / "ordinary.json", "sqeqp", [bond("O", "Zn", 0.5)], elements)
    for settings in EXECUTIONS:
        plans = [
            chargefw.assess(
                target, method="sqeqp", parameter_set=parameters, **settings
            ).default_plan
            for target, parameters in ((molecule, linked), (as_bonds, ordinary))
        ]
        assert plans[0] is not None and plans[1] is not None
        assert plans[0].estimate(threads=1) == plans[1].estimate(threads=1)
        assert plans[0].estimate(threads=1).operations > 0

    unmatched = parameter_set(
        tmp_path / "unmatched.json", "sqeqp", [bond("O", "O", 0.5, "coordination")], elements
    )
    assessment = chargefw.assess(
        molecule, method="sqeqp", parameter_set=unmatched, execution="full"
    )
    assert assessment.default_plan is None


def test_written_mmcif_reads_back_with_the_same_coordination_bonds(tmp_path: Path) -> None:
    # No ordinary bond, and the second coordination bond starts at the oxygen.
    molecule = chargefw.Molecule(
        [30, 8, 8],
        formal_charges=[2, -1, -1],
        coordination_bonds=[[0, 1], [2, 0]],
        coordinates=[[0, 0, 0], [2.0, 0, 0], [-2.0, 0, 0]],
    )
    linked = parameter_set(
        tmp_path / "linked.json", "sqeqp", [bond("O", "Zn", 0.5, "coordination")], ("O", "Zn")
    )
    result = chargefw.calculate(molecule, method="sqeqp", parameter_set=linked)
    path = tmp_path / "result.cif"
    chargefw.io.write(path, result, format="mmcif")
    (read_back,) = chargefw.io.read(path, format="mmcif", bonds="explicit")
    np.testing.assert_array_equal(read_back.coordination_bonds, molecule.coordination_bonds)
    assert len(read_back.bonds) == 0


def test_fixed_ions_keep_their_coordination_bonds_out(tmp_path: Path) -> None:
    # A water between a magnesium and a calcium ion, with a metalc row for each.
    molecules = chargefw.io.read(CIF_FIXTURES / "coordination.cif", format="mmcif")
    document: dict[str, Any] = {
        "metadata": {"id": "coordination-ions", "method": "sqeqp", "name": "Test"},
        "atom": {
            "names": ["electronegativity", "hardness", "width", "q0"],
            "data": [
                {"key": atom_key("H"), "values": [2.0, 6.0, 0.6, 0.0]},
                {"key": atom_key("O"), "values": [3.5, 5.0, 0.7, 0.0]},
                {"key": atom_key("Ca"), "values": [1.0, 3.0, 0.9, 0.0]},
            ],
        },
        "bond": {
            "names": ["kappa"],
            "data": [
                bond("H", "O", 1.0),
                bond("Mg", "O", 0.5, "coordination"),
                bond("Ca", "O", 0.5, "coordination"),
            ],
        },
    }
    path = tmp_path / "ions.json"
    path.write_text(json.dumps(document))
    for execution in ({"execution": "full"}, *({"execution": e, "radius": 12.0} for e in REDUCED)):
        result = chargefw.calculate(
            molecules,
            method="sqeqp",
            parameter_set=chargefw.read_parameter_set(path),
            fixed_ions=["MG"],
            **cast(Any, execution),
        )
        assert values(result)[3] == 2.0
        assert values(result)[4] != 0.0

        assert result.plan is not None
        uses = {record.atom_indices: record.use for record in result.plan.coordination_bonds}
        assert uses == {(3, 0): "fixed_ion", (4, 0): "used"}

    encoded = json.loads(chargefw.io.dumps(result, format="result-json"))
    jsonschema.validate(encoded, json.loads((SCHEMAS / "result-1.schema.json").read_text()))
    records = encoded["calculation_provenance"]["effective"]["coordination_bonds"]
    assert [record["use"] for record in records] == ["fixed_ion", "used"]
    assert records[0]["kappa"] is None and records[1]["kappa"] == 0.5


@pytest.mark.parametrize("method", ["sqeqp", "sqeq0", "sqe"])
@pytest.mark.parametrize("execution", ["cutoff", "cover"])
def test_fragments_with_the_whole_complex_give_the_full_charges(
    tmp_path: Path, method: str, execution: str
) -> None:
    # Zn2+ with two hydroxides, neutral as one part; every fragment contains all of it.
    molecule = hydrated_zinc(as_bonds=False, waters=2, hydroxides=2)
    linked = parameter_set(
        tmp_path / "linked.json",
        method,
        [bond("H", "O", 1.0), bond("O", "Zn", 0.5, "coordination")],
    )
    full = chargefw.calculate(molecule, method=method, parameter_set=linked, execution="full")
    reduced = chargefw.calculate(
        molecule, method=method, parameter_set=linked, execution=cast(Any, execution), radius=12.0
    )
    assert values(full)[0] != 2.0
    np.testing.assert_allclose(values(reduced), values(full), rtol=0.0, atol=1e-10)


@pytest.mark.parametrize("method", ["sqeqp", "sqeq0"])
@pytest.mark.parametrize("execution", ["cutoff", "cover"])
def test_fragments_that_cut_the_complex_use_coordination_bonds_as_bonds(
    tmp_path: Path, method: str, execution: str
) -> None:
    # With the oxygens 6 Å from the zinc, a radius of 8 Å around an atom of one water leaves the
    # other waters out. The same links as ordinary bonds give the charges to compare with, atom by
    # atom. A fluoride has a coordination bond to the zinc that no entry matches, so it stays a part
    # of its own and keeps its charge.
    elements = ("H", "O", "F", "Zn")
    ordinary = parameter_set(
        tmp_path / "o.json", method, [bond("H", "O", 1.0), bond("O", "Zn", 0.5)], elements
    )
    coordinated = parameter_set(
        tmp_path / "c.json",
        method,
        [bond("H", "O", 1.0), bond("O", "Zn", 0.5, "coordination")],
        elements,
    )
    as_bonds, as_links = (
        chargefw.calculate(
            hydrated_zinc(as_bonds=kind, distance=6.0, fluoride=True),
            method=method,
            parameter_set=parameters,
            execution=cast(Any, execution),
            radius=8.0,
        )
        for kind, parameters in ((True, ordinary), (False, coordinated))
    )
    assert values(as_links).tobytes() == values(as_bonds).tobytes()
    assert values(as_links)[-1] == pytest.approx(-1.0, abs=1e-12)
    assert values(as_links)[:-1].sum() == pytest.approx(2.0)

    full = chargefw.calculate(
        hydrated_zinc(as_bonds=False, distance=6.0, fluoride=True),
        method=method,
        parameter_set=coordinated,
        execution="full",
    )
    assert not np.allclose(values(as_links), values(full), rtol=0.0, atol=1e-6)
    assert values(as_links)[0] != 2.0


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


def test_templates_have_coordination_entries_only_when_asked() -> None:
    molecule = hydrated_zinc(as_bonds=False)
    plain = make_parameter_template(molecule, "sqeqp", atom_types="plain")
    assert [key.classifier for key in plain.bond_keys] == ["plain"]

    opted_in = make_parameter_template(
        molecule, "sqeqp", atom_types="bonded", bond_types="bo", coordination_bonds=True
    )
    coordination = [key for key in opted_in.bond_keys if key.classifier == "coordination"]
    # The atom types come from the bonds alone: the zinc has none.
    assert [
        (key.type, [(atom.element, atom.type) for atom in key.atoms]) for key in coordination
    ] == [("*", [("O", "HH"), ("Zn", "")])]

    with pytest.raises(ValueError, match="coordination"):
        make_parameter_template(molecule, "eem", atom_types="plain", coordination_bonds=True)
    with pytest.raises(ValueError, match="coordination"):
        make_parameter_template(
            molecule, "sqeqp", atom_types="plain", bond_types=cast(Any, "coordination")
        )


def test_a_fit_recovers_the_kappa_of_a_coordination_entry(tmp_path: Path) -> None:
    # Zinc complexes with the oxygens at several distances, and charges calculated with a known
    # kappa for the Zn-O coordination bonds.
    molecules = chargefw.MoleculeCollection(
        [hydrated_zinc(as_bonds=False, distance=distance) for distance in (1.9, 2.05, 2.3, 2.6)]
    )
    known = parameter_set(
        tmp_path / "known.json",
        "sqeqp",
        [bond("H", "O", 1.0), bond("O", "Zn", 0.5, "coordination")],
    )
    plan = chargefw.assess(
        molecules, method="sqeqp", parameter_set=known, execution="full"
    ).default_plan
    assert plan is not None
    evaluator = Evaluator(plan)
    (kappa,) = (
        index
        for index, slot in enumerate(evaluator.layout)
        if isinstance(slot.key, chargefw.BondParameterKey) and slot.key.classifier == "coordination"
    )
    assert evaluator.matches[kappa] == 16
    references = evaluator.charges(evaluator.values)

    start = evaluator.values.copy()
    start[kappa] = 2.0
    assert not np.allclose(evaluator.charges(start), references, atol=1e-3)
    result = fit(evaluator, references, start=start, free=[kappa], profile=None)
    assert result.values[kappa] == pytest.approx(0.5, abs=1e-6)
    assert result.rmsd < 1e-8

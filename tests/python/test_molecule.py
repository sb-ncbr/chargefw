"""Owned molecule and collection model checks."""

import gzip
import pickle
from dataclasses import FrozenInstanceError
from gc import collect
from pathlib import Path
from typing import Any, cast

import chargefw
import numpy as np
import pytest


def test_imported_source_mapping_is_owned_and_read_only() -> None:
    contents = """\
@<TRIPOS>MOLECULE
mapping
2 0 0 0 0
SMALL
NO_CHARGES
@<TRIPOS>ATOM
001 C1 0 0 0 C.3
10 O1 1 0 0 O.2
@<TRIPOS>BOND
"""
    collection = chargefw.io.parse(contents, format="mol2", source_name="mapping.mol2")
    molecule = collection[0]
    del collection, contents
    collect()

    assert molecule.atom_ids == ("001", "10")
    mapping = molecule.source_mapping
    assert mapping is not None
    assert mapping.format == "mol2"
    assert mapping.source_connectivity == "explicitly-empty"
    assert mapping.atoms == (
        chargefw.SourceAtomReference(position=0, id="001"),
        chargefw.SourceAtomReference(position=1, id="10"),
    )
    assert mapping.conformers[0].sites == mapping.atoms
    assert mapping.components == ()
    with pytest.raises(FrozenInstanceError):
        setattr(mapping, "format", "mol")

    manual = chargefw.Molecule(
        molecule.atomic_numbers,
        coordinates=molecule.coordinates,
        atom_ids=molecule.atom_ids,
    )
    assert manual.source_mapping is None


def test_molecule_owns_normalized_input() -> None:
    atomic_source = np.array([8, 1, 1, 6], dtype=np.int8)
    formal = np.array([0, 0, 0, -1], dtype=np.int8)
    bonds = np.array([[0, 1, 1], [0, 2, 1], [0, 3, 2]], dtype=np.int32)
    coordinates_source = np.arange(24, dtype=np.float32).reshape(2, 4, 3)
    atom_ids = ["O", 17, np.int64(23), "H"]

    molecule = chargefw.Molecule(
        atomic_source,
        formal_charges=formal,
        bonds=bonds,
        coordinates=coordinates_source[:, :, ::-1],
        name="water-like",
        atom_names=["O", "H1", "H2", "C"],
        conformer_names=["a", "b"],
        source_name="fixture.sdf",
        record_index=3,
        record_id="record-4",
        atom_ids=cast(Any, atom_ids),
    )

    atomic_source[:] = 1
    formal[:] = 9
    bonds[:] = 0
    coordinates_source[:] = 99

    np.testing.assert_array_equal(molecule.atomic_numbers, [8, 1, 1, 6])
    np.testing.assert_array_equal(molecule.formal_charges, [0, 0, 0, -1])
    np.testing.assert_array_equal(molecule.bonds, [[0, 1, 1], [0, 2, 1], [0, 3, 2]])
    assert molecule.coordinates.shape == (2, 4, 3)
    assert molecule.coordinates[0, 0].tolist() == [2.0, 1.0, 0.0]
    assert molecule.source == chargefw.SourceIdentity(
        source_name="fixture.sdf", record_index=3, record_id="record-4"
    )
    assert molecule.atom_ids == ("O", 17, 23, "H")
    assert len(molecule) == 4

    readonly = molecule.atomic_numbers
    # Each access returns a fresh view, so nothing done to one view shows in the next.
    assert molecule.atomic_numbers is not readonly
    assert molecule.atomic_numbers.shape == (4,)
    with pytest.raises(ValueError):
        readonly[0] = 2
    with pytest.raises(ValueError):
        readonly.setflags(write=True)
    with pytest.raises(ValueError):
        molecule.formal_charges[0] = 2
    with pytest.raises(ValueError):
        molecule.bonds[0, 0] = 1
    with pytest.raises(ValueError):
        molecule.coordinates[0, 0, 0] = 1.0
    with pytest.raises(AttributeError):
        setattr(molecule, "name", "changed")


def test_collection_exposes_sequence_operations_and_preserves_identity() -> None:
    molecule = chargefw.Molecule([1])
    collection = chargefw.MoleculeCollection([molecule], name="fixture")

    assert len(collection) == 1
    assert collection[0] is molecule
    sliced = collection[:1]
    assert isinstance(sliced, chargefw.MoleculeCollection)
    assert sliced.molecules == (molecule,)
    assert sliced.name == "fixture"
    assert tuple(collection) == (molecule,)
    assert collection.molecules == (molecule,)
    assert collection.name == "fixture"


def test_coordinate_defaults_and_empty_molecule() -> None:
    no_coordinates = chargefw.Molecule([1])
    assert no_coordinates.coordinates.shape == (0, 1, 3)
    assert no_coordinates.conformer_count == 0
    assert not no_coordinates.has_coordinates
    assert chargefw.Molecule([]).atomic_numbers.dtype == np.dtype(np.int64)

    one_conformer = chargefw.Molecule([1], coordinates=[[0.0, 0.0, 0.0]])
    assert one_conformer.coordinates.shape == (1, 1, 3)
    assert one_conformer.conformer_count == 1


def test_integer_iterables_and_empty_bonds_are_normalized() -> None:
    molecule = chargefw.Molecule((atomic_number for atomic_number in [8, 1, 1]), bonds=[])
    np.testing.assert_array_equal(molecule.atomic_numbers, [8, 1, 1])
    assert molecule.bonds.shape == (0, 3)


def test_object_integer_arrays_are_range_checked() -> None:
    molecule = chargefw.Molecule(np.array([1, 8], dtype=object))
    np.testing.assert_array_equal(molecule.atomic_numbers, [1, 8])
    with pytest.raises(ValueError):
        chargefw.Molecule(np.array([2**100], dtype=object))


def test_supported_atomic_number_boundaries() -> None:
    assert chargefw.Molecule([100]).atomic_numbers[0] == 100
    with pytest.raises(ValueError, match=r"range 1\.\.100"):
        chargefw.Molecule([101])


def test_periodic_table_identifies_supported_elements() -> None:
    table = chargefw.periodic_table
    assert [element.atomic_number for element in table] == list(range(1, 101))
    molecule = chargefw.Molecule([6, 34])
    assert [table[number].symbol for number in molecule.atomic_numbers] == ["C", "Se"]
    assert table["C"] is table[6]
    assert table["C"].group == 14
    assert table["Ce"].group is None
    assert 0 not in table
    assert "c" not in table
    with pytest.raises(KeyError):
        table[101]
    with pytest.raises(TypeError):
        table[cast(Any, True)]
    with pytest.raises(AttributeError):
        cast(Any, table).extra = None


def test_invalid_inputs_are_rejected() -> None:
    invalid_cases = (
        (TypeError, lambda: chargefw.Molecule([1.0])),
        (ValueError, lambda: chargefw.Molecule([0])),
        (ValueError, lambda: chargefw.Molecule([1, 1], bonds=[[0, 1, 4]])),
        (
            ValueError,
            lambda: chargefw.Molecule([1, 1], bonds=[[0, 1, 1], [1, 0, 1]]),
        ),
        (
            ValueError,
            lambda: chargefw.Molecule([1], coordinates=np.empty((0, 1, 2))),
        ),
        (TypeError, lambda: chargefw.Molecule([1], atom_ids=cast(Any, [[]]))),
        (TypeError, lambda: chargefw.Molecule([1], atom_ids=cast(Any, [True]))),
        (ValueError, lambda: chargefw.Molecule([1], atom_ids=[2**100])),
        (TypeError, lambda: chargefw.Molecule([1], atom_names="H")),
        (TypeError, lambda: cast(Any, chargefw.Molecule)([1], [0])),
        (TypeError, lambda: chargefw.Molecule([1], name=cast(Any, None))),
        (TypeError, lambda: chargefw.Molecule([1], source_name=cast(Any, None))),
        (ValueError, lambda: chargefw.SourceIdentity(record_index=-1)),
        (TypeError, lambda: chargefw.SourceIdentity(record_index=cast(Any, 1.5))),
        (TypeError, lambda: chargefw.SourceIdentity(record_index=True)),
        (TypeError, lambda: chargefw.SourceIdentity(record_id=cast(Any, ("record", 1)))),
        (
            TypeError,
            lambda: chargefw.Molecule([1], record_index=cast(Any, np.bool(True))),
        ),
    )
    for error_type, operation in invalid_cases:
        with pytest.raises(error_type):
            operation()


def test_unreadable_input_raises_parse_error(tmp_path: Path) -> None:
    unknown_element = "x\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n" + (
        "    0.0000    0.0000    0.0000 Xx  0  0\nM  END\n$$$$\n"
    )
    # The kind says what to do about it, whichever reader refused the input.
    for contents, format_name, kind in (
        ("", "sdf", "no_records"),
        ("garbage\n", "sdf", "malformed"),
        (unknown_element, "sdf", "malformed"),
        ('{"x": 1}', "molecule-json", "malformed"),
        ('{"schema_version": "2.0"}', "molecule-json", "unsupported"),
        ("data_x\n_entry.id 'x\n", "mmcif", "malformed"),
        ("END\n", "pdb", "no_records"),
    ):
        with pytest.raises(chargefw.ParseError) as refused:
            chargefw.io.parse(contents, format=cast(Any, format_name))
        assert refused.value.kind == kind

    # Where the reader knows it, the error gives where as attributes, and the reason without it.
    with pytest.raises(chargefw.ParseError) as located:
        chargefw.io.parse(unknown_element, format="sdf", source_name="input.sdf")
    error = located.value
    assert (error.source_name, error.line, error.record_index, error.record_id) == (
        "input.sdf",
        5,
        0,
        "x",
    )
    assert "Xx" in error.reason and "input.sdf" not in error.reason
    # The line the error names, as it is in the input.
    assert error.line_text == "    0.0000    0.0000    0.0000 Xx  0  0"
    with pytest.raises(chargefw.ParseError) as crlf:
        chargefw.io.parse(unknown_element.replace("\n", "\r\n"), format="sdf")
    assert crlf.value.line_text == error.line_text
    # Input that stops too early is refused at a line it does not have.
    with pytest.raises(chargefw.ParseError) as truncated:
        chargefw.io.parse("x\n\n", format="sdf")
    assert truncated.value.line == 3 and truncated.value.line_text is None
    assert str(error).startswith("input.sdf:5: record 1 ('x'): ")

    # The error keeps its attributes and notes when pickled, as when a worker process sends it back.
    error.add_note("worker 2")
    copy = pickle.loads(pickle.dumps(error))
    assert copy.__notes__ == ["worker 2"]
    assert type(copy) is chargefw.ParseError and str(copy) == str(error)
    assert vars(copy) == vars(error)

    # A reader that gives no location still leaves the source known.
    with pytest.raises(chargefw.ParseError) as unlocated:
        chargefw.io.parse("data_x\n_entry.id x\n", format="mmcif", source_name="input.cif")
    assert unlocated.value.source_name == "input.cif" and unlocated.value.line is None

    latin1 = tmp_path / "latin1.sdf"
    for ending in (b"\n", b"\r\n", b"\r"):
        latin1.write_bytes(b"title" + ending + b"\xe9" + ending)
        with pytest.raises(chargefw.ParseError) as undecodable:
            chargefw.io.read(latin1, format="sdf")
        assert (undecodable.value.source_name, undecodable.value.line) == (str(latin1), 2)
        assert undecodable.value.kind == "invalid_encoding"
        assert undecodable.value.line_text is None
        assert str(latin1) not in undecodable.value.reason
    with pytest.raises(FileNotFoundError):
        chargefw.io.read(tmp_path / "missing.sdf", format="sdf")


def test_read_decompresses_gzip(tmp_path: Path) -> None:
    plain = Path(__file__).parents[1] / "fixtures" / "synthetic" / "sdf" / "water_3d.sdf"
    compressed = tmp_path / "water_3d.sdf.gz"
    compressed.write_bytes(gzip.compress(plain.read_bytes()))

    expected = chargefw.io.read(plain, format="sdf")[0]
    molecule = chargefw.io.read(compressed, format="sdf")[0]
    np.testing.assert_array_equal(molecule.atomic_numbers, expected.atomic_numbers)
    np.testing.assert_array_equal(molecule.coordinates, expected.coordinates)

    compressed.write_bytes(compressed.read_bytes()[:-8])
    with pytest.raises(chargefw.ParseError) as truncated:
        chargefw.io.read(compressed, format="sdf")
    assert truncated.value.source_name == str(compressed)
    assert truncated.value.kind == "malformed"


def test_invalid_reader_options_are_not_parse_errors() -> None:
    for format_name, option in (
        ("pdb", {"selection": "invalid"}),
        ("mmcif", {"bonds": "invalid"}),
        ("molecule-json", {"conformers": "invalid"}),
    ):
        with pytest.raises(ValueError) as raised:
            chargefw.io.parse("", format=cast(Any, format_name), **cast(Any, option))
        assert not isinstance(raised.value, chargefw.ParseError)


def test_component_dictionary_gives_bonds_only_when_named() -> None:
    fixtures = Path(__file__).parents[1] / "fixtures" / "synthetic"
    # Formaldehyde, which the dictionary has as FOR with a double C=O bond.
    path = fixtures / "components" / "components.txt.gz"
    pdb = (
        "HETATM    1  C   FOR A   1       0.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    2  O   FOR A   1       1.200   0.000   0.000  1.00 20.00           O\n"
        "HETATM    3  H1  FOR A   1      -0.500   0.900   0.000  1.00 20.00           H\n"
        "HETATM    4  H2  FOR A   1      -0.500  -0.900   0.000  1.00 20.00           H\n"
        "END\n"
    )

    with pytest.warns(chargefw.InputWarning, match="unbonded_residue_atoms"):
        unbonded = chargefw.io.parse(pdb, format="pdb")[0]
    assert unbonded.bond_count == 0

    dictionary = chargefw.io.ComponentDictionary(path)
    assert dictionary.version == "2026.11.13.post1"
    # One loaded dictionary, or the path of its file for a single call.
    for components in (dictionary, path, str(path)):
        molecule = chargefw.io.parse(pdb, format="pdb", components=components)[0]
        assert [tuple(bond) for bond in molecule.bonds] == [(0, 1, 2), (0, 2, 1), (0, 3, 1)]
        mapping = molecule.source_mapping
        assert mapping is not None
        assert mapping.policy.components == "2026.11.13.post1"
        assert molecule.import_warnings == ()

    # The other strategies read the file alone, so one dictionary can stay in every call.
    explicit = chargefw.io.parse(pdb, format="pdb", bonds="explicit", components=dictionary)[0]
    assert explicit.bond_count == 0
    assert explicit.source_mapping is not None
    assert explicit.source_mapping.policy.components is None
    assert (
        chargefw.io.parse(pdb, format="pdb", bonds="none", components=dictionary)[0].bond_count == 0
    )

    # A residue with a temporary ligand name is not looked up. Here nothing else tells: each atom
    # has a bond to a water, so none is unbonded, and no bond within the ligand lacks an order.
    ligand = (
        "HETATM    1  C   LIG A   1       0.000   0.000   0.000  1.00 20.00           C\n"
        "HETATM    2  O   LIG A   1       1.200   0.000   0.000  1.00 20.00           O\n"
        "HETATM    3  O   HOH A   2       0.000   3.000   0.000  1.00 20.00           O\n"
        "HETATM    4  O   HOH A   3       1.200   3.000   0.000  1.00 20.00           O\n"
        "CONECT    1    3\n"
        "CONECT    2    4\n"
        "END\n"
    )
    with pytest.warns(chargefw.InputWarning, match="component_entries_rejected"):
        rejected = chargefw.io.parse(ligand, format="pdb", components=dictionary)[0]
    assert rejected.bond_count == 2

    sdf = fixtures / "sdf" / "water_3d.sdf"
    with pytest.raises(ValueError, match="PDB and mmCIF"):
        chargefw.io.read(sdf, format="sdf", components=dictionary)
    with pytest.raises(TypeError):
        chargefw.io.parse(pdb, format="pdb", components=cast(Any, 1))

    with pytest.raises(FileNotFoundError):
        chargefw.io.ComponentDictionary(path.with_name("missing.txt.gz"))
    with pytest.raises(chargefw.ParseError) as other_file:
        chargefw.io.ComponentDictionary(sdf)
    assert other_file.value.kind == "no_records"
    assert other_file.value.source_name == str(sdf)


CIF_FIXTURES = Path(__file__).parents[1] / "fixtures" / "synthetic" / "cif"


def test_coordination_bonds_are_read_apart_from_bonds() -> None:
    # A water between a magnesium and a calcium ion, with metalc rows for both ions.
    plain = chargefw.io.read(CIF_FIXTURES / "fixed_ions.cif", format="mmcif")[0]
    coordinated = chargefw.io.read(CIF_FIXTURES / "coordination.cif", format="mmcif")[0]

    assert plain.coordination_bond_count == 0
    assert plain.coordination_bonds.shape == (0, 2)
    assert coordinated.coordination_bonds.tolist() == [[3, 0], [4, 0]]
    assert coordinated.coordination_bond_count == 2
    assert not coordinated.coordination_bonds.flags.writeable
    assert np.array_equal(coordinated.bonds, plain.bonds)
    templates = chargefw.io.read(
        CIF_FIXTURES / "coordination.cif", format="mmcif", bonds="templates"
    )
    assert templates[0].coordination_bond_count == 0


def test_molecule_accepts_and_validates_coordination_bonds() -> None:
    molecule = chargefw.Molecule(
        [8, 1, 1, 12],
        formal_charges=[0, 0, 0, 2],
        bonds=[[0, 1, 1], [0, 2, 1]],
        coordination_bonds=[[3, 0]],
    )
    assert molecule.coordination_bonds.tolist() == [[3, 0]]
    assert molecule.bond_count == 2

    invalid = (
        [[3, 0, 1]],
        [[3, 4]],
        [[3, 3]],
        [[3, 0], [0, 3]],
        [[1, 0]],  # a pair that a bond already joins
    )
    for links in invalid:
        with pytest.raises(ValueError):
            chargefw.Molecule([8, 1, 1, 12], bonds=[[0, 1, 1], [0, 2, 1]], coordination_bonds=links)


@pytest.mark.parametrize("fixed_ions", [None, ["MG", "CA"]])
@pytest.mark.parametrize("method", ["sqeqp", "sqe", "sqeq0", "eem", "peoe"])
def test_coordination_bonds_leave_calculations_unchanged(
    method: str, fixed_ions: list[str] | None
) -> None:
    def outcome(name: str) -> tuple[object, ...]:
        molecules = chargefw.io.read(CIF_FIXTURES / name, format="mmcif")
        try:
            result = chargefw.calculate(molecules, method=method, fixed_ions=fixed_ions)
        except chargefw.ChargeFWError as error:
            # The two files differ in their data block names, which messages quote.
            return (type(error).__name__, str(error).replace(name.removesuffix(".cif"), "<name>"))
        values = np.asarray(result.assignments[0].values, dtype=np.float64)
        plan = result.plan
        assert plan is not None
        sources = plan.fixed_ions.sources if plan.fixed_ions else ()
        return (
            values.tobytes(),
            plan.parameter_set.id if plan.parameter_set else None,
            tuple((source.component_id, source.atom_index, source.charge) for source in sources),
            tuple(str(issue.kind) for issue in result.input_warnings),
        )

    coordinated, plain = outcome("coordination.cif"), outcome("fixed_ions.cif")
    assert coordinated == plain
    # With the ions fixed, the methods that accept fixed ions calculate; without them, no bundled set
    # has parameters for Mg and Ca, and PEOE does not accept fixed ions.
    calculates = fixed_ions is not None and method != "peoe"
    assert isinstance(coordinated[0], bytes) == calculates

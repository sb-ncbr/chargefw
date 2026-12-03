"""Native molecular input and generated calculation output."""

from __future__ import annotations

import contextlib
import gzip
import warnings
import zlib
from collections.abc import Sequence
from os import PathLike
from pathlib import Path
from typing import TYPE_CHECKING, Literal, get_args

from .._arrays import index_array
from .._calculation_values import CalculationResult
from .._chargefw import io as _native_io
from .._core import (
    ImportIssue,
    Molecule,
    MoleculeCollection,
    SourceAtomReference,
    SourceComponentInstance,
    SourceConformerReference,
    SourceHierarchyLabels,
    SourceMapping,
    SourcePolicy,
    SourceStructuralLabels,
)
from .._errors import ParseError
from .._issues import location_arguments
from .._warnings import IMPORT_WARNING_KINDS, ChargeFWWarning, InputWarning, issue_warnings

if TYPE_CHECKING:
    from .._chargefw.calculation import _NativeExecutionResult

type InputFormat = Literal["mol", "sdf", "mol2", "molecule-json", "pdb", "mmcif"]
type OutputFormat = Literal["mol2", "mmcif", "pqr", "result-json"]
type RecordSelection = Literal["all", "polymers-and-ligands", "polymers"]
type BondStrategy = Literal["none", "explicit", "templates", "hybrid"]
type ConformerSelection = Literal["first", "all"]
type IfExists = Literal["error", "replace"]
type ExistingCharges = Literal["error", "replace", "append"]

INPUT_FORMATS: tuple[InputFormat, ...] = ("mol", "sdf", "mol2", "molecule-json", "pdb", "mmcif")
OUTPUT_FORMATS: tuple[OutputFormat, ...] = ("mol2", "mmcif", "pqr", "result-json")
_STRUCTURAL_FORMATS = frozenset(("pdb", "mmcif"))


def _replace_existing(if_exists: IfExists) -> bool:
    """Whether charges that are already there may be replaced."""

    if not isinstance(if_exists, str):
        raise TypeError("if_exists must be a string")
    if if_exists not in ("error", "replace"):
        raise ValueError("if_exists must be 'error' or 'replace'")
    return if_exists == "replace"


def _existing_charges(if_exists: ExistingCharges) -> ExistingCharges:
    """Validate what to do with charges that are already in an mmCIF structure."""

    if not isinstance(if_exists, str):
        raise TypeError("if_exists must be a string")
    if if_exists not in get_args(ExistingCharges.__value__):
        raise ValueError("if_exists must be 'error', 'replace', or 'append'")
    return if_exists


_MULTI_CONFORMER_FORMATS = frozenset(("molecule-json", "pdb", "mmcif"))
_OPTION_VALUES: dict[str, tuple[str, ...]] = {
    "selection": get_args(RecordSelection.__value__),
    "bonds": get_args(BondStrategy.__value__),
    "conformers": get_args(ConformerSelection.__value__),
}


def _file_bytes(path: Path) -> bytes:
    """The contents of a file, decompressed when it is gzip-compressed."""

    data = path.read_bytes()
    if data.startswith(b"\x1f\x8b"):
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError, zlib.error) as error:
            raise ParseError(str(error), kind="malformed", source_name=str(path)) from None
    return data


class ComponentDictionary:
    """Bonds of chemical components by residue name, for reading PDB and mmCIF files.

    ``path`` is the data file of the ``chargefw-ccd`` package, ``chargefw_ccd.path()``. Pass the
    object as ``components`` to the reading functions; one object serves any number of calls.
    """

    __slots__ = ("_native",)

    def __init__(self, path: str | PathLike[str]) -> None:
        if not isinstance(path, (str, PathLike)):
            raise TypeError("path must be a string or path-like value")
        source_path = Path(path)
        self._native = _native_io._ComponentDictionary(_file_bytes(source_path), str(source_path))

    @property
    def version(self) -> str:
        """The version of the package the file came from, such as ``"2026.11.13"``."""

        return self._native.version

    def __repr__(self) -> str:
        return f"<chargefw.io.ComponentDictionary version {self.version}>"


def _native_components(
    components: ComponentDictionary | str | PathLike[str] | None,
    format: InputFormat,
    bonds: BondStrategy,
) -> _native_io._ComponentDictionary | None:
    """Check ``components`` against the other options and load a dictionary given as a path."""

    if components is None:
        return None
    if format not in _STRUCTURAL_FORMATS:
        raise ValueError("components is only supported for PDB and mmCIF input")
    if not isinstance(components, (ComponentDictionary, str, PathLike)):
        raise TypeError("components must be a ComponentDictionary or the path of its file")
    # The other strategies take no bonds from a dictionary, so its file is not opened for them.
    if bonds not in ("templates", "hybrid"):
        return None
    if isinstance(components, ComponentDictionary):
        return components._native
    return ComponentDictionary(components)._native


class _ImportedMolecule(Molecule):
    __slots__ = ("_import_warnings", "_native_input_metadata")

    _import_warnings: tuple[ImportIssue, ...]
    _native_input_metadata: _native_io._NativeInputMetadata

    @property
    def import_warnings(self) -> tuple[ImportIssue, ...]:
        """Cautions from reading this molecule's file."""

        return self._import_warnings


def _molecule(payload: _native_io.MoleculePayload) -> Molecule:
    coordinates = payload["coordinates"] or None
    import_metadata = payload["import_metadata"]

    def atom_reference(
        value: _native_io.AtomReferencePayload,
    ) -> SourceAtomReference:
        position, source_id, labels = value
        return SourceAtomReference(
            position=position,
            id=source_id,
            structural_labels=None
            if labels is None
            else SourceStructuralLabels(
                author=SourceHierarchyLabels(**labels["author"]),
                label=SourceHierarchyLabels(**labels["label"]),
                entity=labels["entity"],
                insertion_code=labels["insertion_code"],
                alternate_location=labels["alternate_location"],
                segment=labels["segment"],
            ),
        )

    source_mapping = (
        None
        if import_metadata is None
        else SourceMapping(
            format=import_metadata["format"],
            atoms=tuple(atom_reference(value) for value in import_metadata["atoms"]),
            conformers=tuple(
                SourceConformerReference(
                    position=position,
                    id=source_id,
                    sites=tuple(atom_reference(value) for value in sites),
                )
                for position, source_id, sites in import_metadata["conformers"]
            ),
            source_connectivity=import_metadata["source_connectivity"],
            policy=SourcePolicy(**import_metadata["policy"]),
            components=tuple(
                SourceComponentInstance(
                    component_id=component_id, atom_indices=index_array(atom_indices)
                )
                for component_id, atom_indices in import_metadata["components"]
            ),
        )
    )
    result = _ImportedMolecule(
        atomic_numbers=payload["atomic_numbers"],
        formal_charges=payload["formal_charges"],
        bonds=payload["bonds"],
        coordination_bonds=payload["coordination_bonds"],
        coordinates=coordinates,
        name=payload["name"],
        atom_names=payload["atom_names"],
        conformer_names=payload["conformer_names"],
        source_name=payload["source_name"],
        record_index=payload["record_index"],
        record_id=payload["record_id"],
        atom_ids=(
            None
            if source_mapping is None
            else tuple(
                reference.position if reference.id is None else reference.id
                for reference in source_mapping.atoms
            )
        ),
    )
    object.__setattr__(result, "_source_mapping", source_mapping)
    object.__setattr__(
        result,
        "_import_warnings",
        tuple(
            ImportIssue(
                kind=issue["kind"],
                message=issue["message"],
                line=issue["line"],
                **location_arguments(issue),
            )
            for issue in payload["import_warnings"]
        ),
    )
    object.__setattr__(result, "_native_input_metadata", payload["native_input_metadata"])
    return result


def _collection(payloads: list[_native_io.MoleculePayload], source_name: str) -> MoleculeCollection:
    molecules = tuple(_molecule(payload) for payload in payloads)
    return MoleculeCollection(molecules, name=source_name)


def _validate_options(
    format: InputFormat,
    selection: RecordSelection,
    bonds: BondStrategy | None,
    conformers: ConformerSelection,
) -> None:
    if not isinstance(format, str):
        raise TypeError("format must be a string")
    if format not in INPUT_FORMATS:
        raise ValueError(f"unsupported molecular input format: {format}")
    # Checked here, so that the native reader rejects only the input, as a ParseError.
    for name, value in (("selection", selection), ("bonds", bonds), ("conformers", conformers)):
        if name == "bonds" and value is None:
            continue
        if not isinstance(value, str):
            raise TypeError(f"{name} must be a string")
        if value not in _OPTION_VALUES[name]:
            allowed = ", ".join(repr(choice) for choice in _OPTION_VALUES[name])
            raise ValueError(f"{name} must be one of {allowed}")
    if format not in _STRUCTURAL_FORMATS:
        if selection != "all":
            raise ValueError("selection is only supported for PDB and mmCIF input")
        if bonds is not None:
            raise ValueError("bonds is only supported for PDB and mmCIF input")
    if format not in _MULTI_CONFORMER_FORMATS and conformers != "all":
        raise ValueError("conformers is only supported for molecule JSON, PDB, and mmCIF input")


def parse(
    contents: str,
    *,
    format: InputFormat,
    source_name: str = "",
    selection: RecordSelection = "all",
    bonds: BondStrategy | None = None,
    conformers: ConformerSelection = "all",
    components: ComponentDictionary | str | PathLike[str] | None = None,
) -> MoleculeCollection:
    """Parse molecular text using an explicitly selected native reader."""

    collection = _parse(contents, format, source_name, selection, bonds, conformers, components)
    # Raised here rather than in a helper, so that the traceback ends at this function.
    for message, category in _import_warnings(collection):
        warnings.warn(message, category, stacklevel=2)
    return collection


def _parse(
    contents: str,
    format: InputFormat,
    source_name: str,
    selection: RecordSelection,
    bonds: BondStrategy | None,
    conformers: ConformerSelection,
    components: ComponentDictionary | str | PathLike[str] | None,
) -> MoleculeCollection:
    if not isinstance(contents, str):
        raise TypeError("contents must be a string")
    if not isinstance(source_name, str):
        raise TypeError("source_name must be a string")
    _validate_options(format, selection, bonds, conformers)
    bond_strategy = "hybrid" if bonds is None else bonds
    dictionary = _native_components(components, format, bond_strategy)
    # Input a reader refuses raises ParseError. Any other exception from a reader is not a refusal
    # of the input.
    try:
        payloads = _native_io._parse(
            contents, source_name, format, selection, bond_strategy, conformers, dictionary
        )
    except ParseError as error:
        if error.line is not None:
            # The readers end lines at LF and drop a CR before it. The text is split no further than
            # the line. A line past the end, as for input that stops too early, has no text, and
            # what follows the last LF is not a line.
            # Looking the line up must not replace the refusal, whatever goes wrong.
            with contextlib.suppress(Exception):
                parts = contents.split("\n", error.line)
                if len(parts) > error.line or (len(parts) == error.line and parts[-1]):
                    error.line_text = parts[error.line - 1].removesuffix("\r")
        raise
    return _collection(payloads, source_name)


def _import_warnings(
    collection: MoleculeCollection,
) -> list[tuple[str, type[ChargeFWWarning]]]:
    def describe(index: int) -> str:
        molecule = collection[index]
        name = f" ({molecule.name!r})" if molecule.name else ""
        source = f"{collection.name}: " if collection.name else ""
        return f"{source}record {index + 1}{name}"

    return issue_warnings(
        (
            (index, issue)
            for index, molecule in enumerate(collection)
            for issue in molecule.import_warnings
        ),
        kinds=IMPORT_WARNING_KINDS,
        category=InputWarning,
        molecule_count=len(collection),
        describe=describe,
        attribute="molecule.import_warnings",
    )


def read(
    path: str | PathLike[str],
    *,
    format: InputFormat,
    selection: RecordSelection = "all",
    bonds: BondStrategy | None = None,
    conformers: ConformerSelection = "all",
    components: ComponentDictionary | str | PathLike[str] | None = None,
) -> MoleculeCollection:
    """Read UTF-8 molecular text, optionally gzip-compressed, with an explicitly selected reader."""

    if not isinstance(path, (str, PathLike)):
        raise TypeError("path must be a string or path-like value")
    source_path = Path(path)
    data = _file_bytes(source_path)
    try:
        # Lines end with LF, CRLF, or CR, as when reading text in Python.
        contents = data.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
    except UnicodeDecodeError as error:
        before = data[: error.start].replace(b"\r\n", b"\n").replace(b"\r", b"\n")
        line = before.count(b"\n") + 1
        raise ParseError(
            str(error),
            kind="invalid_encoding",
            source_name=str(source_path),
            line=line,
        ) from None
    collection = _parse(
        contents,
        format,
        str(source_path),
        selection,
        bonds,
        conformers,
        components,
    )
    # Raised here rather than in a helper, so that the traceback ends at this function.
    for message, category in _import_warnings(collection):
        warnings.warn(message, category, stacklevel=2)
    return collection


def _native_results(
    result: CalculationResult | Sequence[CalculationResult],
) -> list[_NativeExecutionResult]:
    results = [result] if isinstance(result, CalculationResult) else result
    if isinstance(results, (str, bytes)) or not isinstance(results, Sequence):
        raise TypeError("result must be a CalculationResult or a sequence of them")
    if not all(isinstance(value, CalculationResult) for value in results):
        raise TypeError("result must be a CalculationResult or a sequence of them")
    return [value._native for value in results]


def dumps(
    result: CalculationResult | Sequence[CalculationResult],
    *,
    format: OutputFormat,
) -> str:
    """Serialize a calculation result through a native output writer.

    mmCIF also accepts several results for the same molecules, one charge set each.
    """

    results = _native_results(result)
    if not isinstance(format, str):
        raise TypeError("format must be a string")
    if format not in OUTPUT_FORMATS:
        raise ValueError(f"unsupported calculation output format: {format}")
    return _native_io._dumps(results, format)


def write(
    path: str | PathLike[str],
    result: CalculationResult | Sequence[CalculationResult],
    *,
    format: OutputFormat,
) -> None:
    """Serialize a calculation result as UTF-8 text.

    mmCIF also accepts several results for the same molecules, one charge set each.
    """

    if not isinstance(path, (str, PathLike)):
        raise TypeError("path must be a string or path-like value")
    contents = dumps(result, format=format)
    Path(path).write_text(contents, encoding="utf-8")


def annotate(
    path: str | PathLike[str],
    result: CalculationResult | Sequence[CalculationResult],
    *,
    if_exists: ExistingCharges = "error",
) -> None:
    """Write the PDB or mmCIF input of a result, as mmCIF, with its charges added.

    The file has the whole structure of the input; only the atoms that were calculated get charges.
    Several results for the same molecules become one charge set each.
    """

    if not isinstance(path, (str, PathLike)):
        raise TypeError("path must be a string or path-like value")
    contents = _native_io._annotate_mmcif(_native_results(result), _existing_charges(if_exists))
    Path(path).write_text(contents, encoding="utf-8")


__all__ = [
    "InputFormat",
    "OutputFormat",
    "INPUT_FORMATS",
    "OUTPUT_FORMATS",
    "RecordSelection",
    "BondStrategy",
    "ConformerSelection",
    "IfExists",
    "ExistingCharges",
    "ComponentDictionary",
    "parse",
    "read",
    "dumps",
    "write",
    "annotate",
]

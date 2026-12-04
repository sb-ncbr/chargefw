"""Shared private type aliases."""

from typing import Literal

type MethodOptionValue = bool | int | float | str
type PortableId = str | int
type RequestedExecution = Literal["auto", "full", "cutoff", "cover"]
type ParameterMatching = Literal["strict", "permissive"]
type MethodScope = Literal["recommended", "all"]
type ResourceThreshold = int | Literal["unlimited"]
type AtomClassifier = Literal["plain", "hbo", "bonded", "degree", "group"]
type TemplateAtomClassifier = Literal["plain", "hbo", "bonded", "degree"]
type BondClassifier = Literal["plain", "bo", "coordination"]
# Templates derive bond types from ordinary bonds, which have no coordination type.
type TemplateBondClassifier = Literal["plain", "bo"]
type ExecutionMode = Literal["full", "cutoff", "cover"]
type CoordinationBondUse = Literal["used", "no_entry", "fixed_ion"]
type CalculationPhase = Literal[
    "computation_started",
    "computation_finished",
    "target_started",
    "target_finished",
    "fragment_progress",
]
type ExecutionIssueKind = Literal["resource_threshold_exceeded", "unsupported_execution_mode"]
type InputIssueKind = Literal["hydrogens_missing", "atoms_too_close"]
type ChargeIssueKind = Literal["charge_out_of_range"]
type FailureKind = Literal["no_solution", "not_converged", "invalid_parameter_value"]
type ParseErrorKind = Literal[
    "no_records", "invalid_encoding", "malformed", "unsupported", "inconsistent_models"
]
type RequestErrorKind = Literal[
    "unknown_method",
    "unknown_parameter_set",
    "incompatible_parameter_set",
    "invalid_method_option",
    "invalid_execution",
    "invalid_fixed_ions",
]
type OutputErrorKind = Literal[
    "missing_coordinates",
    "unsupported_shape",
    "unrepresentable",
    "target_mismatch",
    "existing_charges",
    "no_charges",
    "unsupported_source",
]
type ImportIssueKind = Literal[
    "partial_charges_ignored",
    "coordinates_2d_ignored",
    "v3000_bond_order_ignored",
    "aromatic_bonds_converted",
    "symmetry_connections_ignored",
    "unbonded_residue_atoms",
    "bond_orders_unknown",
    "component_entries_rejected",
]
type PrerequisiteIssueKind = Literal[
    "invalid_options",
    "missing_feature",
    "invalid_geometry",
    "unsupported_molecule",
    "missing_parameters",
    "unknown_parameters",
    "parameter_classification_failed",
    "unsupported_fixed_ions",
]
type MethodOptionType = Literal["boolean", "integer", "floating_point", "string"]
type ParameterScope = Literal["common", "atom", "bond"]
type ExecutionStatus = Literal[
    "success",
    "no_executable_plan",
    "numerical_failure",
    "cancelled",
]

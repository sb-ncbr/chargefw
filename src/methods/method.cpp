#include <chargefw/methods/method.h>

#include "methods/coordination_links.h"
#include "methods/geometry_issue_messages.h"

#include <chargefw/features/prepared_molecule.h>

#include <cstddef>
#include <exception>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace chargefw::methods {
namespace {

auto add_invalid_options_issue(PrerequisiteResult& result, const std::exception& error) -> void {
    result.issues.push_back(
        PrerequisiteIssue{.kind = PrerequisiteIssueKind::invalid_options, .message = error.what()});
}

auto add_coordinate_prerequisite_issues(const features::PreparedMolecule& prepared,
                                        PrerequisiteResult& result) -> void {
    const auto& molecule = prepared.molecule();
    const auto defects = prepared.geometry_defects();
    for (std::size_t conformer_index = 0; conformer_index < defects.size(); ++conformer_index) {
        const auto& nonfinite_atom = defects[conformer_index].nonfinite_atom;
        const auto& coincident = defects[conformer_index].coincident_atoms;

        if (nonfinite_atom.has_value()) {
            auto location = core::IssueLocation{.conformer_index = conformer_index,
                                                .atom_index = nonfinite_atom,
                                                .atom_indices = {*nonfinite_atom}};
            auto message = detail::invalid_geometry_message(molecule, location);
            result.issues.push_back(
                PrerequisiteIssue{.kind = PrerequisiteIssueKind::invalid_geometry,
                                  .message = std::move(message),
                                  .location = std::move(location)});
            continue;
        }

        if (coincident.has_value()) {
            auto location =
                core::IssueLocation{.conformer_index = conformer_index,
                                    .atom_index = coincident->second,
                                    .other_atom_index = coincident->first,
                                    .atom_indices = {coincident->first, coincident->second}};
            auto message = detail::invalid_geometry_message(molecule, location);
            result.issues.push_back(
                PrerequisiteIssue{.kind = PrerequisiteIssueKind::invalid_geometry,
                                  .message = std::move(message),
                                  .location = std::move(location)});
        }
    }
}

} // namespace

auto to_string(const ComplexityTerm value) -> std::string_view {
    switch (value) {
    case ComplexityTerm::constant:
        return "O(1)";
    case ComplexityTerm::atoms:
        return "O(n)";
    case ComplexityTerm::bonds:
        return "O(m)";
    case ComplexityTerm::atoms_plus_bonds:
        return "O(n + m)";
    case ComplexityTerm::atoms_squared:
        return "O(n^2)";
    case ComplexityTerm::atoms_cubed:
        return "O(n^3)";
    case ComplexityTerm::bonds_squared:
        return "O(m^2)";
    case ComplexityTerm::bonds_cubed:
        return "O(m^3)";
    case ComplexityTerm::atoms_plus_bonds_squared:
        return "O((n + m)^2)";
    case ComplexityTerm::atoms_plus_bonds_cubed:
        return "O((n + m)^3)";
    case ComplexityTerm::atoms_squared_plus_bonds_squared:
        return "O(n^2 + m^2)";
    }
    throw std::invalid_argument{"unknown complexity term"};
}

auto Method::requires_parameters() const -> bool {
    return requirements().requires_parameters();
}

auto Method::check_method_prerequisites(const MethodPrerequisiteInput& input) const
    -> PrerequisiteResult {
    PrerequisiteResult result;

    try {
        validate_method_options(option_schema(), input.method_options);
    } catch (const std::exception& error) {
        add_invalid_options_issue(result, error);
    }

    const auto method_requirements = requirements();
    const auto& molecule = input.prepared_molecule.molecule();

    if (method_requirements.coordinates && !molecule.has_coordinates()) {
        result.issues.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::missing_feature,
            .message = "the method requires coordinates, but the molecule has none"});
    }
    if (method_requirements.coordinates && molecule.has_coordinates()) {
        add_coordinate_prerequisite_issues(input.prepared_molecule, result);
    }
    // A method that moves charge along coordination bonds can use them in place of bonds, if a
    // parameter set has entries for them; check_classified_prerequisites() checks that.
    const auto coordination_bonds = method_requirements.supports_coordination_bonds
                                        ? molecule.coordination_bond_count()
                                        : std::size_t{0};
    if (method_requirements.bonds && molecule.atom_count() > 1 && molecule.bond_count() == 0 &&
        coordination_bonds == 0) {
        result.issues.push_back(
            PrerequisiteIssue{.kind = PrerequisiteIssueKind::missing_feature,
                              .message = "the method requires bonds, but the molecule has none"});
    }

    add_method_specific_prerequisite_issues(input, result);

    return result;
}

auto Method::check_classified_prerequisites(
    const features::PreparedMolecule& prepared_molecule,
    const parameters::ParameterClassification& classification) const -> PrerequisiteResult {
    PrerequisiteResult result;
    const auto method_requirements = requirements();
    const auto& molecule = prepared_molecule.molecule();
    if (!method_requirements.supports_coordination_bonds ||
        molecule.coordination_bond_count() == 0) {
        return result;
    }

    const auto matched = detail::matched_coordination_bonds(molecule, classification);
    if (method_requirements.bonds && molecule.atom_count() > 1 && molecule.bond_count() == 0 &&
        matched.empty()) {
        result.issues.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::missing_feature,
            .message = "the method requires bonds, but the molecule has only coordination bonds, "
                       "and the parameter set has no entries for them"});
        return result;
    }

    add_classified_prerequisite_issues(prepared_molecule, matched, result);
    return result;
}

auto Method::add_method_specific_prerequisite_issues(const MethodPrerequisiteInput& /* unused */,
                                                     PrerequisiteResult& /* unused */) const
    -> void {}

auto Method::add_classified_prerequisite_issues(
    const features::PreparedMolecule& /* unused */,
    const std::span<const core::CoordinationBond> /* unused */,
    PrerequisiteResult& /* unused */) const -> void {}

} // namespace chargefw::methods

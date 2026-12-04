#include <chargefw/features/prepared_molecule.h>
#include <chargefw/methods/method.h>
#include <chargefw/methods/parameter_prerequisites.h>
#include <chargefw/parameters/classification/parameter_classifier.h>

#include "methods/parameter_issue_messages.h"

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::methods {
namespace {

struct ParameterPrerequisiteResult {
    std::vector<PrerequisiteIssue> issues;
    std::optional<parameters::ParameterClassification> classification;

    [[nodiscard]] explicit operator bool() const noexcept {
        return issues.empty();
    }
};

auto add_missing_parameter_issue(ParameterPrerequisiteResult& result, std::string message) -> void {
    result.issues.push_back(PrerequisiteIssue{.kind = PrerequisiteIssueKind::missing_parameters,
                                              .message = std::move(message)});
}

// A value the method does not use would be ignored, so a set made for another version of the
// method, with a term this version lacks, would give charges without that term.
auto check_unknown_parameter_names(const std::string_view section,
                                   const std::span<const std::string_view> known,
                                   const std::vector<std::string_view>& names,
                                   ParameterPrerequisiteResult& result) -> void {
    auto unknown = std::vector<std::string_view>{};
    for (const auto name : names) {
        if (std::ranges::find(known, name) == known.end() &&
            std::ranges::find(unknown, name) == unknown.end()) {
            unknown.push_back(name);
        }
    }
    if (unknown.empty()) {
        return;
    }
    auto listed = std::string{};
    for (const auto name : unknown) {
        listed += (listed.empty() ? "'" : ", '") + std::string{name} + "'";
    }
    result.issues.push_back(
        PrerequisiteIssue{.kind = PrerequisiteIssueKind::unknown_parameters,
                          .message = "the parameter set has " + std::string{section} +
                                     " parameters the method does not use: " + listed});
}

template <typename Entries>
[[nodiscard]] auto entry_parameter_names(const Entries& entries) -> std::vector<std::string_view> {
    auto names = std::vector<std::string_view>{};
    for (const auto& entry : entries) {
        for (const auto& parameter : entry.parameters) {
            names.emplace_back(parameter.name);
        }
    }
    return names;
}

auto check_unknown_parameters(const MethodRequirements& requirements,
                              const parameters::ParameterSet& parameter_set,
                              ParameterPrerequisiteResult& result) -> void {
    auto common = std::vector<std::string_view>{};
    for (const auto& parameter : parameter_set.common().parameters()) {
        common.emplace_back(parameter.name);
    }
    check_unknown_parameter_names("common", requirements.common_parameters, common, result);
    check_unknown_parameter_names("atom", requirements.atom_parameters,
                                  entry_parameter_names(parameter_set.atom().entries()), result);
    check_unknown_parameter_names("bond", requirements.bond_parameters,
                                  entry_parameter_names(parameter_set.bond().entries()), result);
}

auto check_common_parameters(const MethodRequirements& requirements,
                             const parameters::ParameterSet& parameter_set,
                             ParameterPrerequisiteResult& result) -> void {
    for (const auto name : requirements.common_parameters) {
        if (!parameter_set.common().contains(name)) {
            add_missing_parameter_issue(result, "the parameter set is missing common parameter '" +
                                                    std::string{name} + "'");
        }
    }
}

auto check_atom_parameter_names(const MethodRequirements& requirements,
                                const parameters::ParameterSet& parameter_set,
                                ParameterPrerequisiteResult& result) -> void {
    if (!requirements.requires_atom_parameters()) {
        return;
    }

    if (parameter_set.atom().empty()) {
        add_missing_parameter_issue(result, "the parameter set has no atom parameter entries");
        return;
    }

    for (std::size_t entry_index = 0; entry_index < parameter_set.atom().size(); ++entry_index) {
        for (const auto name : requirements.atom_parameters) {
            if (!parameter_set.atom().contains(entry_index, name)) {
                add_missing_parameter_issue(
                    result, "atom parameter entry " + std::to_string(entry_index + 1) +
                                " of the parameter set is missing parameter '" + std::string{name} +
                                "'");
            }
        }
    }
}

auto check_bond_parameter_names(const MethodRequirements& requirements,
                                const parameters::ParameterSet& parameter_set,
                                ParameterPrerequisiteResult& result) -> void {
    if (!requirements.requires_bond_parameters()) {
        return;
    }

    if (parameter_set.bond().empty()) {
        add_missing_parameter_issue(result, "the parameter set has no bond parameter entries");
        return;
    }

    for (std::size_t entry_index = 0; entry_index < parameter_set.bond().size(); ++entry_index) {
        for (const auto name : requirements.bond_parameters) {
            if (!parameter_set.bond().contains(entry_index, name)) {
                add_missing_parameter_issue(
                    result, "bond parameter entry " + std::to_string(entry_index + 1) +
                                " of the parameter set is missing parameter '" + std::string{name} +
                                "'");
            }
        }
    }
}

// One issue for the atoms without parameters and one for the bonds, not one per atom or bond.
auto add_classification_issues(ParameterPrerequisiteResult& result,
                               const std::vector<parameters::ClassificationIssue>& issues,
                               const core::Molecule& molecule) -> void {
    auto atoms = std::vector<std::size_t>{};
    auto bonds = std::vector<std::size_t>{};
    for (const auto& issue : issues) {
        switch (issue.kind) {
        case parameters::ClassificationIssueKind::missing_atom_parameter:
            atoms.push_back(*issue.location.atom_index);
            break;
        case parameters::ClassificationIssueKind::missing_bond_parameter:
            bonds.push_back(*issue.location.bond_index);
            break;
        }
    }
    if (!atoms.empty()) {
        result.issues.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::parameter_classification_failed,
            .message = detail::missing_atom_parameters_message(molecule, atoms),
            .location = {.atom_index = atoms.front(), .atom_indices = std::move(atoms)}});
    }
    if (!bonds.empty()) {
        result.issues.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::parameter_classification_failed,
            .message = detail::missing_bond_parameters_message(molecule, bonds),
            .location = {.bond_index = bonds.front(), .bond_indices = std::move(bonds)}});
    }
}

auto check_molecule_parameters(const Method& method,
                               const features::PreparedMolecule& prepared_molecule,
                               const parameters::ParameterSet& parameter_set,
                               const parameters::ClassificationOptions& classification_options)
    -> ParameterPrerequisiteResult {
    ParameterPrerequisiteResult result;

    const auto requirements = method.requirements();

    if (!requirements.requires_parameters()) {
        return result;
    }

    if (!parameter_set.method_id().empty() && parameter_set.method_id() != method.id()) {
        add_missing_parameter_issue(result, "the parameter set belongs to method '" +
                                                std::string{parameter_set.method_id()} + "'");
        return result;
    }

    check_unknown_parameters(requirements, parameter_set, result);
    check_common_parameters(requirements, parameter_set, result);
    check_atom_parameter_names(requirements, parameter_set, result);
    check_bond_parameter_names(requirements, parameter_set, result);

    if (!result.issues.empty()) {
        return result;
    }

    if (requirements.requires_atom_parameters() || requirements.requires_bond_parameters()) {
        const auto classification = parameters::try_classify_parameters(
            prepared_molecule.topology(), parameter_set, classification_options);

        if (!classification) {
            add_classification_issues(result, classification.issues(),
                                      prepared_molecule.molecule());
            return result;
        }

        // Which coordination bonds the set matched can change the method's bonded parts.
        auto classified = method.check_classified_prerequisites(prepared_molecule,
                                                                classification.classification());
        if (!classified) {
            std::ranges::move(classified.issues, std::back_inserter(result.issues));
            return result;
        }

        result.classification = classification.classification();
    }

    return result;
}

} // namespace

auto check_parameter_prerequisites(const Method& method,
                                   const features::PreparedMoleculeCollection& molecules,
                                   const parameters::ParameterSet& parameter_set,
                                   const parameters::ClassificationOptions& classification_options)
    -> CollectionParameterPrerequisiteResult {
    auto result = CollectionParameterPrerequisiteResult{};

    // Entries for coordination bonds would be ignored by a method that does not use them, so the
    // charges would not be the ones the set was made for.
    const auto requirements = method.requirements();
    if (!requirements.supports_coordination_bonds &&
        std::ranges::any_of(parameter_set.bond().entries(),
                            [](const parameters::BondParameterEntry& entry) {
                                return entry.key.bond.classification ==
                                       parameters::BondParameterClassificationKind::coordination;
                            })) {
        result.issues.push_back(
            PrerequisiteIssue{.kind = PrerequisiteIssueKind::unknown_parameters,
                              .message = "the parameter set has bond entries with the "
                                         "coordination classifier, which the method does not use"});
        return result;
    }

    result.classifications.reserve(molecules.size());

    for (std::size_t molecule_index = 0; molecule_index < molecules.size(); ++molecule_index) {
        const auto molecule_result = check_molecule_parameters(
            method, molecules[molecule_index], parameter_set, classification_options);

        if (!molecule_result) {
            for (const auto& issue : molecule_result.issues) {
                result.issues.push_back(issue);
                result.issues.back().molecule_index = molecule_index;
            }

            continue;
        }

        if (molecule_result.classification.has_value()) {
            result.classifications.push_back(*molecule_result.classification);
        }
    }

    if (!result.issues.empty()) {
        result.classifications.clear();
    }

    return result;
}

} // namespace chargefw::methods

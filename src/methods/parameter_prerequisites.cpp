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

auto add_missing_parameter_issue(std::vector<PrerequisiteIssue>& issues, std::string message)
    -> void {
    issues.push_back(PrerequisiteIssue{.kind = PrerequisiteIssueKind::missing_parameters,
                                       .message = std::move(message)});
}

// A value the method does not use would be ignored, so a set made for another version of the
// method, with a term this version lacks, would give charges without that term.
auto check_unknown_parameter_names(const std::string_view section,
                                   const std::span<const std::string_view> known,
                                   const std::vector<std::string_view>& names,
                                   std::vector<PrerequisiteIssue>& issues) -> void {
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
    issues.push_back(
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
                              std::vector<PrerequisiteIssue>& issues) -> void {
    auto common = std::vector<std::string_view>{};
    for (const auto& parameter : parameter_set.common().parameters()) {
        common.emplace_back(parameter.name);
    }
    check_unknown_parameter_names("common", requirements.common_parameters, common, issues);
    check_unknown_parameter_names("atom", requirements.atom_parameters,
                                  entry_parameter_names(parameter_set.atom().entries()), issues);
    check_unknown_parameter_names("bond", requirements.bond_parameters,
                                  entry_parameter_names(parameter_set.bond().entries()), issues);
}

auto check_common_parameters(const MethodRequirements& requirements,
                             const parameters::ParameterSet& parameter_set,
                             std::vector<PrerequisiteIssue>& issues) -> void {
    for (const auto name : requirements.common_parameters) {
        if (!parameter_set.common().contains(name)) {
            add_missing_parameter_issue(issues, "the parameter set is missing common parameter '" +
                                                    std::string{name} + "'");
        }
    }
}

// Every entry of a section must have every parameter the method needs from it.
template <typename Section>
auto check_entry_parameter_names(const std::string_view section,
                                 const std::span<const std::string_view> required,
                                 const Section& entries, std::vector<PrerequisiteIssue>& issues)
    -> void {
    if (required.empty()) {
        return;
    }

    if (entries.empty()) {
        add_missing_parameter_issue(issues, "the parameter set has no " + std::string{section} +
                                                " parameter entries");
        return;
    }

    for (std::size_t entry_index = 0; entry_index < entries.size(); ++entry_index) {
        for (const auto name : required) {
            if (!entries.contains(entry_index, name)) {
                add_missing_parameter_issue(
                    issues,
                    std::string{section} + " parameter entry " + std::to_string(entry_index + 1) +
                        " of the parameter set is missing parameter '" + std::string{name} + "'");
            }
        }
    }
}

// The problems of the parameter set itself, whichever molecules it is used for.
[[nodiscard]] auto check_parameter_set(const Method& method, const MethodRequirements& requirements,
                                       const parameters::ParameterSet& parameter_set)
    -> std::vector<PrerequisiteIssue> {
    auto issues = std::vector<PrerequisiteIssue>{};

    if (!parameter_set.method_id().empty() && parameter_set.method_id() != method.id()) {
        add_missing_parameter_issue(issues, "the parameter set belongs to method '" +
                                                std::string{parameter_set.method_id()} + "'");
        return issues;
    }

    // Entries for coordination bonds would be ignored by a method that does not use them, so the
    // charges would not be the ones the set was made for.
    if (!requirements.supports_coordination_bonds &&
        std::ranges::any_of(parameter_set.bond().entries(),
                            [](const parameters::BondParameterEntry& entry) {
                                return entry.key.bond.classification ==
                                       parameters::BondParameterClassificationKind::coordination;
                            })) {
        issues.push_back(
            PrerequisiteIssue{.kind = PrerequisiteIssueKind::unknown_parameters,
                              .message = "the parameter set has bond entries with the "
                                         "coordination classifier, which the method does not use"});
        return issues;
    }

    check_unknown_parameters(requirements, parameter_set, issues);
    check_common_parameters(requirements, parameter_set, issues);
    check_entry_parameter_names("atom", requirements.atom_parameters, parameter_set.atom(), issues);
    check_entry_parameter_names("bond", requirements.bond_parameters, parameter_set.bond(), issues);
    return issues;
}

// One issue for the atoms without parameters and one for the bonds, not one per atom or bond.
auto add_classification_issues(std::vector<PrerequisiteIssue>& result,
                               const std::vector<parameters::ClassificationIssue>& issues,
                               const core::Molecule& molecule, const std::size_t molecule_index)
    -> void {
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
        result.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::parameter_classification_failed,
            .message = detail::missing_atom_parameters_message(molecule, atoms),
            .molecule_index = molecule_index,
            .location = {.atom_index = atoms.front(), .atom_indices = std::move(atoms)}});
    }
    if (!bonds.empty()) {
        result.push_back(PrerequisiteIssue{
            .kind = PrerequisiteIssueKind::parameter_classification_failed,
            .message = detail::missing_bond_parameters_message(molecule, bonds),
            .molecule_index = molecule_index,
            .location = {.bond_index = bonds.front(), .bond_indices = std::move(bonds)}});
    }
}

} // namespace

auto check_parameter_prerequisites(const Method& method,
                                   const features::PreparedMoleculeCollection& molecules,
                                   const parameters::ParameterSet& parameter_set,
                                   const parameters::ClassificationOptions& classification_options)
    -> CollectionParameterPrerequisiteResult {
    auto result = CollectionParameterPrerequisiteResult{};

    const auto requirements = method.requirements();
    if (!requirements.requires_parameters()) {
        return result;
    }

    result.issues = check_parameter_set(method, requirements, parameter_set);
    if (!result.issues.empty() || !requirements.requires_parameter_classification()) {
        return result;
    }

    result.classifications.reserve(molecules.size());
    for (std::size_t molecule_index = 0; molecule_index < molecules.size(); ++molecule_index) {
        const auto& prepared_molecule = molecules[molecule_index];
        const auto classification = parameters::try_classify_parameters(
            prepared_molecule.topology(), parameter_set, classification_options);
        if (!classification) {
            add_classification_issues(result.issues, classification.issues(),
                                      prepared_molecule.molecule(), molecule_index);
            continue;
        }

        // Which coordination bonds the set matched can change the method's bonded parts.
        auto classified = method.check_classified_prerequisites(prepared_molecule,
                                                                classification.classification());
        if (!classified) {
            for (auto& issue : classified.issues) {
                issue.molecule_index = molecule_index;
                result.issues.push_back(std::move(issue));
            }
            continue;
        }

        result.classifications.push_back(classification.classification());
    }

    if (!result.issues.empty()) {
        result.classifications.clear();
    }

    return result;
}

} // namespace chargefw::methods

#include <chargefw/parameterization/parameter_entries.h>

#include "calculation/assessment_access.h"

#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/methods/method.h>
#include <chargefw/parameters/classification/parameter_classification.h>
#include <chargefw/parameters/models/parameter_set.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::parameterization {
namespace {

using calculation::detail::AssessmentAccess;

[[nodiscard]] auto parameter_set(const calculation::ExecutionPlan& plan)
    -> const parameters::ParameterSet& {
    const auto* set = plan.parameter_set();
    if (set == nullptr) {
        throw std::invalid_argument{"method '" + std::string{plan.method().id()} +
                                    "' has no parameters"};
    }
    return *set;
}

} // namespace

auto entry_counts(const calculation::ExecutionPlan& plan) -> EntryCounts {
    const auto classifications = AssessmentAccess::classifications(plan);
    const auto& set = parameter_set(plan);
    auto result = EntryCounts{.atoms = std::vector<std::size_t>(set.atom().size(), 0),
                              .bonds = std::vector<std::size_t>(set.bond().size(), 0)};
    for (const auto& classification : classifications) {
        for (const auto entry : classification.atom().parameter_entry_indices()) {
            ++result.atoms[entry];
        }
        for (const auto entry : classification.bond().parameter_entry_indices()) {
            ++result.bonds[entry];
        }
        for (const auto& entry : classification.coordination().parameter_entry_indices()) {
            if (entry.has_value()) {
                ++result.bonds[*entry];
            }
        }
    }
    return result;
}

auto atom_entries(const calculation::ExecutionPlan& plan)
    -> std::vector<std::vector<std::optional<std::size_t>>> {
    const auto classifications = AssessmentAccess::classifications(plan);
    static_cast<void>(parameter_set(plan));
    const auto& molecules = AssessmentAccess::source_molecules(plan);
    // With fixed ions, each classification covers the active part of its molecule, whose atoms
    // map back to the molecule's atoms through the partition.
    const auto* partition = AssessmentAccess::partition(plan);
    if (classifications.size() != molecules.size()) {
        throw std::logic_error{"the plan does not classify every molecule of its assessment"};
    }
    auto result = std::vector<std::vector<std::optional<std::size_t>>>{};
    result.reserve(molecules.size());
    for (std::size_t index = 0; index < molecules.size(); ++index) {
        auto& entries = result.emplace_back(molecules[index].atom_count());
        const auto atoms = classifications[index].atom().parameter_entry_indices();
        if (atoms.empty()) {
            continue;
        }
        if (partition == nullptr) {
            if (atoms.size() != entries.size()) {
                throw std::logic_error{"an atom classification does not cover its molecule"};
            }
            std::ranges::copy(atoms, entries.begin());
            continue;
        }
        const auto& active = partition->targets.at(index).active_atom_indices;
        if (atoms.size() != active.size()) {
            throw std::logic_error{"an atom classification does not cover the active atoms"};
        }
        for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
            entries.at(active[atom]) = atoms[atom];
        }
    }
    return result;
}

auto single_bond_entries(const calculation::ExecutionPlan& plan) -> std::vector<SingleBondEntry> {
    const auto classifications = AssessmentAccess::classifications(plan);
    const auto& set = parameter_set(plan);
    const auto& molecules = AssessmentAccess::source_molecules(plan);
    constexpr auto none = std::numeric_limits<std::size_t>::max();

    auto matched = std::vector<bool>(set.atom().size(), false);
    auto single_bonded = std::vector<bool>(set.atom().size(), true);
    // The atom entry of the one-bond atom of every bond of each bond entry, or none; a bond entry
    // with bonds that disagree follows no single atom entry.
    auto follows = std::vector<std::optional<std::size_t>>(set.bond().size());
    auto mixed = std::vector<bool>(set.bond().size(), false);
    auto bonds_of = std::vector<std::vector<std::size_t>>(set.atom().size());

    // A link is a bond, or a coordination bond that the parameter set matched: what charge moves
    // along. `entry` is its bond entry, absent for a bond of a set without bond entries.
    struct Link {
        std::size_t first;
        std::size_t second;
        std::optional<std::size_t> entry;
    };

    for (std::size_t index = 0; index < classifications.size(); ++index) {
        const auto& molecule = molecules.at(index);
        const auto atoms = classifications[index].atom().parameter_entry_indices();
        const auto bonds = classifications[index].bond().parameter_entry_indices();
        const auto& coordination = classifications[index].coordination();
        // With fixed ions, the classification covers the calculated part, not the molecule.
        const auto aligned = atoms.size() == molecule.atom_count() &&
                             (bonds.empty() || bonds.size() == molecule.bond_count());
        if (!aligned) {
            // Its atoms and links are not looked at, so neither its atom entries nor its bond
            // entries are known to follow single-bonded atoms.
            for (const auto atom : atoms) {
                matched[atom] = true;
                single_bonded[atom] = false;
            }
            for (const auto entry : bonds) {
                mixed[entry] = true;
            }
            for (const auto& entry : coordination.parameter_entry_indices()) {
                if (entry.has_value()) {
                    mixed[*entry] = true;
                }
            }
            continue;
        }

        auto links = std::vector<Link>{};
        links.reserve(molecule.bond_count());
        for (std::size_t bond = 0; bond < molecule.bond_count(); ++bond) {
            links.push_back({.first = molecule.bond(bond).first_atom_index(),
                             .second = molecule.bond(bond).second_atom_index(),
                             .entry = bonds.empty() ? std::nullopt : std::optional{bonds[bond]}});
        }
        for (std::size_t link = 0; link < molecule.coordination_bond_count(); ++link) {
            if (const auto entry = coordination.entry(link)) {
                links.push_back({.first = molecule.coordination_bonds()[link].first_atom_index(),
                                 .second = molecule.coordination_bonds()[link].second_atom_index(),
                                 .entry = entry});
            }
        }
        auto degree = std::vector<std::size_t>(molecule.atom_count(), 0);
        for (const auto& link : links) {
            ++degree[link.first];
            ++degree[link.second];
        }
        for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
            matched[atoms[atom]] = true;
            if (degree[atom] != 1) {
                single_bonded[atoms[atom]] = false;
            }
        }
        for (const auto& link : links) {
            const auto ends = static_cast<int>(degree[link.first] == 1) +
                              static_cast<int>(degree[link.second] == 1);
            if (ends == 2) {
                // Both atoms have one link, as in HCl, also without bond parameters.
                single_bonded[atoms[link.first]] = false;
                single_bonded[atoms[link.second]] = false;
            }
            if (!link.entry.has_value()) {
                continue;
            }
            const auto end = ends != 1                 ? none
                             : degree[link.first] == 1 ? atoms[link.first]
                                                       : atoms[link.second];
            const auto entry = *link.entry;
            if (end != none) {
                bonds_of[end].push_back(entry);
            }
            if (!follows[entry].has_value()) {
                follows[entry] = end;
            } else if (*follows[entry] != end) {
                mixed[entry] = true;
            }
        }
    }

    auto result = std::vector<SingleBondEntry>(set.atom().size());
    for (std::size_t entry = 0; entry < result.size(); ++entry) {
        auto own = std::move(bonds_of[entry]);
        std::ranges::sort(own);
        own.erase(std::ranges::unique(own).begin(), own.end());
        result[entry].single_bonded = matched[entry] && single_bonded[entry];
        result[entry].exclusive_bonds = std::ranges::all_of(
            own, [&](const std::size_t bond) { return !mixed[bond] && follows[bond] == entry; });
        result[entry].bond_entries = std::move(own);
    }
    return result;
}

} // namespace chargefw::parameterization

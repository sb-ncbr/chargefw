#include "fixed_charge_partition.h"

#include "core/diagnostic_description.h"

#include <chargefw/calculation/request_error.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::calculation::detail {
namespace {

[[noreturn]] auto refuse(const std::string& reason) -> void {
    throw RequestError{RequestErrorKind::invalid_fixed_ions, reason};
}

[[nodiscard]] auto source_description(const core::Molecule& molecule,
                                      const std::size_t molecule_index,
                                      const std::size_t atom_index) -> std::string {
    return "fixed charge source at " +
           core::detail::molecule_description(molecule, molecule_index) + ", " +
           core::detail::atom_description(molecule, atom_index);
}

// The sources of each molecule in atom order, each naming an existing atom once.
[[nodiscard]] auto group_sources(const core::MoleculeCollection& molecules,
                                 const FixedIons& fixed_ions)
    -> std::vector<std::vector<FixedAtomCharge>> {
    auto grouped = std::vector<std::vector<FixedAtomCharge>>(molecules.size());
    for (const auto& source : fixed_ions.sources) {
        if (source.molecule_index >= molecules.size()) {
            refuse("fixed charge source molecule index " + std::to_string(source.molecule_index) +
                   " is out of range (molecule count " + std::to_string(molecules.size()) + ")");
        }
        const auto& molecule = molecules[source.molecule_index];
        if (source.atom_index >= molecule.atom_count()) {
            refuse("fixed charge source at " +
                   core::detail::molecule_description(molecule, source.molecule_index) +
                   " has atom index " + std::to_string(source.atom_index) +
                   " out of range (atom count " + std::to_string(molecule.atom_count()) + ")");
        }
        if (!std::isfinite(source.charge)) {
            refuse(source_description(molecule, source.molecule_index, source.atom_index) +
                   " has non-finite charge");
        }
        grouped[source.molecule_index].push_back(source);
    }
    for (std::size_t molecule_index = 0; molecule_index < grouped.size(); ++molecule_index) {
        auto& sources = grouped[molecule_index];
        std::ranges::sort(sources, {}, &FixedAtomCharge::atom_index);
        const auto duplicate =
            std::ranges::adjacent_find(sources, {}, &FixedAtomCharge::atom_index);
        if (duplicate != sources.end()) {
            refuse("duplicate " + source_description(molecules[molecule_index], molecule_index,
                                                     duplicate->atom_index));
        }
    }
    return grouped;
}

auto check_conformer(const core::Molecule& molecule, const std::size_t molecule_index,
                     const std::size_t conformer_index,
                     const std::span<const FixedAtomCharge> sources, const std::vector<bool>& fixed)
    -> void {
    const auto place = core::detail::issue_place(molecule, molecule_index, conformer_index) + ", ";
    const auto positions = molecule.conformers()[conformer_index].positions();
    for (std::size_t atom_index = 0; atom_index < positions.size(); ++atom_index) {
        const auto& position = positions[atom_index];
        if (!std::isfinite(position.x) || !std::isfinite(position.y) ||
            !std::isfinite(position.z)) {
            refuse("fixed ions have non-finite coordinates at " + place +
                   core::detail::atom_description(molecule, atom_index));
        }
    }
    // Source positions with their atom indices, sorted for lookup by position.
    auto source_positions = std::vector<std::pair<core::Position, std::size_t>>{};
    source_positions.reserve(sources.size());
    for (const auto& source : sources) {
        source_positions.emplace_back(positions[source.atom_index], source.atom_index);
    }
    std::ranges::sort(source_positions);
    for (std::size_t atom_index = 0; atom_index < positions.size(); ++atom_index) {
        if (fixed[atom_index]) {
            continue;
        }
        const auto found = std::ranges::lower_bound(source_positions, positions[atom_index], {},
                                                    &std::pair<core::Position, std::size_t>::first);
        if (found != source_positions.end() && found->first == positions[atom_index]) {
            refuse("fixed charge source at " + place +
                   core::detail::atom_description(molecule, found->second) +
                   " coincides with active " +
                   core::detail::atom_description(molecule, atom_index));
        }
    }
}

auto check_molecule(const core::Molecule& molecule, const std::size_t molecule_index,
                    const std::span<const FixedAtomCharge> sources) -> void {
    auto fixed = std::vector<bool>(molecule.atom_count(), false);
    for (const auto& source : sources) {
        fixed[source.atom_index] = true;
    }
    for (const auto& bond : molecule.bonds()) {
        const auto first = bond.first_atom_index();
        const auto second = bond.second_atom_index();
        if (fixed[first] || fixed[second]) {
            const auto [source, other] =
                fixed[first] ? std::pair{first, second} : std::pair{second, first};
            refuse(source_description(molecule, molecule_index, source) + " is bonded to " +
                   core::detail::atom_description(molecule, other));
        }
    }
    if (sources.size() == molecule.atom_count()) {
        refuse("fixed ions leave no active atoms in " +
               core::detail::molecule_description(molecule, molecule_index));
    }
    if (molecule.conformer_count() == 0) {
        refuse("fixed ions require a conformer in " +
               core::detail::molecule_description(molecule, molecule_index));
    }
    for (std::size_t index = 0; index < molecule.conformer_count(); ++index) {
        check_conformer(molecule, molecule_index, index, sources, fixed);
    }
}

} // namespace

auto make_fixed_charge_partition(const core::MoleculeCollection& molecules,
                                 const FixedIons& fixed_ions) -> FixedChargePartition {
    auto sources_by_molecule = group_sources(molecules, fixed_ions);
    auto active_molecules = std::vector<core::Molecule>{};
    auto targets = std::vector<FixedChargePartitionTarget>(molecules.size());
    active_molecules.reserve(molecules.size());

    for (std::size_t molecule_index = 0; molecule_index < molecules.size(); ++molecule_index) {
        const auto& source_molecule = molecules[molecule_index];
        auto& target = targets[molecule_index];
        target.sources = std::move(sources_by_molecule[molecule_index]);
        if (!target.sources.empty()) {
            check_molecule(source_molecule, molecule_index, target.sources);
        }

        const auto no_active_index = std::numeric_limits<std::size_t>::max();
        auto original_to_active =
            std::vector<std::size_t>(source_molecule.atom_count(), no_active_index);
        auto active_atoms = std::vector<core::Atom>{};
        active_atoms.reserve(source_molecule.atom_count() - target.sources.size());
        auto source_iterator = target.sources.begin();
        for (std::size_t original_index = 0; original_index < source_molecule.atom_count();
             ++original_index) {
            if (source_iterator != target.sources.end() &&
                source_iterator->atom_index == original_index) {
                ++source_iterator;
                continue;
            }
            original_to_active[original_index] = target.active_atom_indices.size();
            target.active_atom_indices.push_back(original_index);
            active_atoms.push_back(source_molecule.atom(original_index));
            target.active_charge += source_molecule.atom(original_index).formal_charge();
        }

        auto active_bonds = std::vector<core::Bond>{};
        active_bonds.reserve(source_molecule.bond_count());
        for (std::size_t original_bond_index = 0;
             original_bond_index < source_molecule.bond_count(); ++original_bond_index) {
            const auto& original_bond = source_molecule.bond(original_bond_index);
            const auto active_first = original_to_active[original_bond.first_atom_index()];
            const auto active_second = original_to_active[original_bond.second_atom_index()];
            if (active_first == no_active_index || active_second == no_active_index) {
                throw std::logic_error{
                    "validated fixed-charge partition contains a bond to a fixed source"};
            }
            active_bonds.emplace_back(active_first, active_second, original_bond.order());
            target.active_bond_indices.push_back(original_bond_index);
        }

        auto active_coordination = std::vector<core::CoordinationBond>{};
        for (std::size_t original_index = 0;
             original_index < source_molecule.coordination_bond_count(); ++original_index) {
            const auto& link = source_molecule.coordination_bonds()[original_index];
            const auto active_first = original_to_active[link.first_atom_index()];
            const auto active_second = original_to_active[link.second_atom_index()];
            if (active_first == no_active_index || active_second == no_active_index) {
                continue;
            }
            active_coordination.emplace_back(active_first, active_second);
            target.active_coordination_indices.push_back(original_index);
        }

        auto active_conformers = std::vector<core::Conformer>{};
        active_conformers.reserve(source_molecule.conformer_count());
        target.source_positions.reserve(source_molecule.conformer_count());
        for (const auto& original_conformer : source_molecule.conformers()) {
            auto active_positions = std::vector<core::Position>{};
            active_positions.reserve(target.active_atom_indices.size());
            for (const auto original_atom_index : target.active_atom_indices) {
                active_positions.push_back(original_conformer.positions()[original_atom_index]);
            }
            active_conformers.emplace_back(std::move(active_positions),
                                           std::string{original_conformer.name()});

            if (target.sources.empty()) {
                continue;
            }
            auto source_positions = std::vector<core::Position>{};
            source_positions.reserve(target.sources.size());
            for (const auto& source : target.sources) {
                source_positions.push_back(original_conformer.positions()[source.atom_index]);
            }
            target.source_positions.push_back(std::move(source_positions));
        }
        active_molecules.emplace_back(
            std::move(active_atoms), std::move(active_bonds), std::move(active_conformers),
            std::string{source_molecule.name()}, std::move(active_coordination));
    }

    return {core::MoleculeCollection{std::move(active_molecules), std::string{molecules.name()}},
            std::move(targets)};
}

auto validate_partition_active_molecules(const features::PreparedMoleculeCollection& molecules,
                                         const FixedChargePartition& partition) -> void {
    if (partition.active_molecules.size() != molecules.size() ||
        partition.targets.size() != molecules.size()) {
        throw std::invalid_argument{
            "prepared molecule collection does not match fixed-charge partition"};
    }
    for (std::size_t index = 0; index < molecules.size(); ++index) {
        if (std::addressof(molecules[index].molecule()) !=
            std::addressof(partition.active_molecules[index])) {
            throw std::invalid_argument{
                "prepared molecule collection does not match fixed-charge partition"};
        }
    }
}

auto materialize_fixed_point_sources(const FixedChargePartitionTarget& target,
                                     const std::optional<std::size_t> conformer_index)
    -> std::vector<methods::FixedPointSource> {
    auto fixed_sources = std::vector<methods::FixedPointSource>{};
    if (target.sources.empty()) {
        return fixed_sources;
    }
    if (!conformer_index.has_value()) {
        throw std::invalid_argument{"fixed-charge source requires a conformer index"};
    }

    const auto& positions = target.source_positions.at(*conformer_index);
    fixed_sources.reserve(target.sources.size());
    for (std::size_t source_index = 0; source_index < target.sources.size(); ++source_index) {
        fixed_sources.push_back(methods::FixedPointSource{positions.at(source_index),
                                                          target.sources[source_index].charge});
    }
    return fixed_sources;
}

auto reassemble_fixed_charge_results(const charges::ChargeSet& active_charges,
                                     const FixedChargePartition& partition) -> charges::ChargeSet {
    auto assignments = std::vector<charges::ChargeAssignment>{};
    assignments.reserve(active_charges.size());
    for (const auto& active_assignment : active_charges.assignments()) {
        const auto molecule_index = active_assignment.target.molecule_index;
        const auto& target = partition.targets.at(molecule_index);
        if (active_assignment.charges.size() != target.active_atom_indices.size()) {
            throw std::invalid_argument{
                "active charge count does not match fixed-charge partition for " +
                core::detail::molecule_description(partition.active_molecules[molecule_index],
                                                   molecule_index)};
        }

        auto values =
            std::vector<double>(target.active_atom_indices.size() + target.sources.size());
        for (std::size_t active_index = 0; active_index < target.active_atom_indices.size();
             ++active_index) {
            values.at(target.active_atom_indices[active_index]) =
                active_assignment.charges.at(active_index);
        }
        for (const auto& source : target.sources) {
            values.at(source.atom_index) = source.charge;
        }
        assignments.push_back(
            {active_assignment.target, charges::AtomicCharges{std::move(values)}});
    }

    const auto parameter_set_id = active_charges.parameter_set_id();
    return charges::ChargeSet{std::string{active_charges.method_id()}, std::move(assignments),
                              parameter_set_id.has_value()
                                  ? std::optional<std::string>{std::string{*parameter_set_id}}
                                  : std::nullopt};
}

} // namespace chargefw::calculation::detail

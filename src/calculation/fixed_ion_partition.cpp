#include "calculation/fixed_ion_partition.h"

#include "core/diagnostic_description.h"

#include <chargefw/calculation/request_error.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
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

// `molecule` with only these atoms, in ascending order; the others have no bonds. Adds the indices
// of the coordination bonds between the atoms to `coordination_bonds`.
[[nodiscard]] auto molecule_part(const core::Molecule& molecule,
                                 const std::vector<std::size_t>& atoms,
                                 std::vector<std::size_t>& coordination_bonds) -> core::Molecule {
    constexpr auto left_out = std::numeric_limits<std::size_t>::max();
    auto part_index = std::vector<std::size_t>(molecule.atom_count(), left_out);
    auto part_atoms = std::vector<core::Atom>{};
    part_atoms.reserve(atoms.size());
    for (const auto atom : atoms) {
        part_index[atom] = part_atoms.size();
        part_atoms.push_back(molecule.atom(atom));
    }

    auto part_bonds = std::vector<core::Bond>{};
    part_bonds.reserve(molecule.bond_count());
    for (const auto& bond : molecule.bonds()) {
        part_bonds.emplace_back(part_index[bond.first_atom_index()],
                                part_index[bond.second_atom_index()], bond.order());
    }
    auto part_coordination = std::vector<core::CoordinationBond>{};
    for (std::size_t index = 0; index < molecule.coordination_bond_count(); ++index) {
        const auto& bond = molecule.coordination_bonds()[index];
        const auto first = part_index[bond.first_atom_index()];
        const auto second = part_index[bond.second_atom_index()];
        if (first != left_out && second != left_out) {
            part_coordination.emplace_back(first, second);
            coordination_bonds.push_back(index);
        }
    }
    auto part_conformers = std::vector<core::Conformer>{};
    for (const auto& conformer : molecule.conformers()) {
        auto positions = std::vector<core::Position>{};
        positions.reserve(atoms.size());
        for (const auto atom : atoms) {
            positions.push_back(conformer.positions()[atom]);
        }
        part_conformers.emplace_back(std::move(positions), std::string{conformer.name()});
    }
    return core::Molecule{std::move(part_atoms), std::move(part_bonds), std::move(part_conformers),
                          std::string{molecule.name()}, std::move(part_coordination)};
}

} // namespace

FixedIonPartition::FixedIonPartition(const core::MoleculeCollection& supplied,
                                     const FixedIons& ions) {
    if (ions.sources.empty()) {
        return;
    }
    auto ions_by_molecule = group_sources(supplied, ions);
    auto calculated = std::vector<core::Molecule>{};
    calculated.reserve(supplied.size());
    for (std::size_t index = 0; index < supplied.size(); ++index) {
        const auto& molecule = supplied[index];
        auto& entry = molecules_.emplace_back();
        entry.ions = std::move(ions_by_molecule[index]);
        if (!entry.ions.empty()) {
            check_molecule(molecule, index, entry.ions);
        }

        auto ion = entry.ions.begin();
        for (std::size_t atom = 0; atom < molecule.atom_count(); ++atom) {
            if (ion != entry.ions.end() && ion->atom_index == atom) {
                ++ion;
            } else {
                entry.atoms.push_back(atom);
            }
        }
        calculated.push_back(molecule_part(molecule, entry.atoms, entry.coordination_bonds));

        for (const auto& conformer : molecule.conformers()) {
            auto& sources = entry.point_sources.emplace_back();
            for (const auto& fixed : entry.ions) {
                sources.push_back({conformer.positions()[fixed.atom_index], fixed.charge});
            }
        }
    }
    calculated_ = core::MoleculeCollection{std::move(calculated), std::string{supplied.name()}};
}

auto FixedIonPartition::ions() const -> std::optional<FixedIons> {
    if (empty()) {
        return std::nullopt;
    }
    auto result = FixedIons{};
    for (const auto& molecule : molecules_) {
        result.sources.insert(result.sources.end(), molecule.ions.begin(), molecule.ions.end());
    }
    return result;
}

auto FixedIonPartition::ions(const std::size_t molecule) const -> std::span<const FixedAtomCharge> {
    return empty() ? std::span<const FixedAtomCharge>{} : molecules_.at(molecule).ions;
}

auto FixedIonPartition::point_sources(const std::size_t molecule,
                                      const std::optional<std::size_t> conformer) const
    -> std::span<const methods::FixedPointSource> {
    if (ions(molecule).empty()) {
        return {};
    }
    // A method that supports fixed ions uses coordinates, so its targets are conformers.
    return molecules_.at(molecule).point_sources.at(conformer.value());
}

auto FixedIonPartition::supplied_atom(const std::size_t molecule, const std::size_t atom) const
    -> std::size_t {
    return empty() ? atom : molecules_.at(molecule).atoms.at(atom);
}

auto FixedIonPartition::supplied_coordination_bond(const std::size_t molecule,
                                                   const std::size_t bond) const -> std::size_t {
    return empty() ? bond : molecules_.at(molecule).coordination_bonds.at(bond);
}

auto FixedIonPartition::supplied_location(const std::size_t molecule,
                                          core::IssueLocation location) const
    -> core::IssueLocation {
    if (location.atom_index.has_value()) {
        location.atom_index = supplied_atom(molecule, *location.atom_index);
    }
    if (location.other_atom_index.has_value()) {
        location.other_atom_index = supplied_atom(molecule, *location.other_atom_index);
    }
    // Calculated atoms are in the order of the supplied ones, so the list stays sorted.
    for (auto& atom : location.atom_indices) {
        atom = supplied_atom(molecule, atom);
    }
    return location;
}

auto FixedIonPartition::with_ions(charges::ChargeSet calculated) const -> charges::ChargeSet {
    if (empty()) {
        return calculated;
    }
    auto assignments = std::vector<charges::ChargeAssignment>{};
    assignments.reserve(calculated.size());
    for (const auto& assignment : calculated.assignments()) {
        const auto molecule_index = assignment.target.molecule_index;
        const auto& molecule = molecules_.at(molecule_index);
        const auto& atoms = molecule.atoms;
        if (assignment.charges.size() != atoms.size()) {
            throw std::logic_error{
                "calculated charge count does not match the atoms without fixed ions for " +
                core::detail::molecule_description(calculated_[molecule_index], molecule_index)};
        }
        auto values = std::vector<double>(atoms.size() + molecule.ions.size());
        for (std::size_t atom = 0; atom < atoms.size(); ++atom) {
            values.at(atoms[atom]) = assignment.charges[atom];
        }
        for (const auto& ion : molecule.ions) {
            values.at(ion.atom_index) = ion.charge;
        }
        assignments.push_back({assignment.target, charges::AtomicCharges{std::move(values)}});
    }
    const auto parameter_set_id = calculated.parameter_set_id();
    return charges::ChargeSet{std::string{calculated.method_id()}, std::move(assignments),
                              parameter_set_id.has_value()
                                  ? std::optional<std::string>{std::string{*parameter_set_id}}
                                  : std::nullopt};
}

} // namespace chargefw::calculation::detail

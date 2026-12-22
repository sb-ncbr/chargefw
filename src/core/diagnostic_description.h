#pragma once

#include <chargefw/core/molecule.h>
#include <chargefw/core/periodic_table.h>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::core::detail {

[[nodiscard]] inline auto bond_order_description(const BondOrder order) -> std::string_view {
    switch (order) {
    case BondOrder::SINGLE:
        return "single";
    case BondOrder::DOUBLE:
        return "double";
    case BondOrder::TRIPLE:
        return "triple";
    }
    return "unknown";
}

[[nodiscard]] inline auto atom_description(const Molecule& molecule, const std::size_t atom_index)
    -> std::string {
    const auto& atom = molecule.atom(atom_index);
    auto description = "atom " + std::to_string(atom_index + 1) + " (";
    if (!atom.name().empty()) {
        description += "source name '" + std::string{atom.name()} + "', ";
    }
    description += std::string{element_symbol(atom.atomic_number())} + ", formal charge " +
                   (atom.formal_charge() > 0 ? "+" : "") + std::to_string(atom.formal_charge()) +
                   ")";
    return description;
}

[[nodiscard]] inline auto bond_description(const Molecule& molecule, const std::size_t bond_index)
    -> std::string {
    const auto& bond = molecule.bond(bond_index);
    return "bond " + std::to_string(bond_index + 1) + " between " +
           atom_description(molecule, bond.first_atom_index()) + " and " +
           atom_description(molecule, bond.second_atom_index()) + ", " +
           std::string{bond_order_description(bond.order())} + " bond";
}

[[nodiscard]] inline auto molecule_description(const Molecule& molecule,
                                               const std::size_t molecule_index) -> std::string {
    auto description = "molecule " + std::to_string(molecule_index + 1);
    if (!molecule.name().empty()) {
        description += " ('" + std::string{molecule.name()} + "')";
    }
    return description;
}

// Where an issue is, for people: the molecule, and the conformer when the issue has one. Issue
// messages name neither, so every text that shows an issue starts with this.
[[nodiscard]] inline auto issue_place(const Molecule& molecule, const std::size_t molecule_index,
                                      const std::optional<std::size_t> conformer_index)
    -> std::string {
    auto place = molecule_description(molecule, molecule_index);
    if (conformer_index.has_value()) {
        place += ", conformer " + std::to_string(*conformer_index + 1);
    }
    return place;
}

// The atoms per element, most frequent first, such as "C: 2860, O: 797".
[[nodiscard]] inline auto element_counts_description(const Molecule& molecule,
                                                     const std::span<const std::size_t> atoms)
    -> std::string {
    auto counts = std::map<int, std::size_t>{};
    for (const auto atom_index : atoms) {
        ++counts[molecule.atom(atom_index).atomic_number()];
    }
    auto ordered = std::vector<std::pair<int, std::size_t>>{counts.begin(), counts.end()};
    std::ranges::stable_sort(ordered, std::ranges::greater{}, &std::pair<int, std::size_t>::second);
    auto description = std::string{};
    for (const auto& [atomic_number, count] : ordered) {
        if (!description.empty()) {
            description += ", ";
        }
        description += std::string{element_symbol(atomic_number)} + ": " + std::to_string(count);
    }
    return description;
}

} // namespace chargefw::core::detail

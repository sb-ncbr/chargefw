#include <chargefw/core/periodic_table.h>
#include <chargefw/parameters/classification/parameter_classifier.h>

#include "core/diagnostic_description.h"
#include "parameters/classification/classification_checks.h"
#include "parameters/classification/type_keys.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace chargefw::parameters {
namespace {

auto permissive_bond_order_type(const core::BondOrder order) -> std::string {
    const auto value = static_cast<int>(core::bond_order_value(order));
    return std::to_string(std::max(1, value - 1));
}

auto highest_bond_order_rank(const features::TopologyFeatures& topology,
                             const std::size_t atom_index) -> int {
    const auto& molecule = topology.molecule();
    auto highest = 0;

    for (const auto bond_index : topology.incident_bond_indices(atom_index)) {
        highest = std::max(
            highest, static_cast<int>(core::bond_order_value(molecule.bond(bond_index).order())));
    }

    return highest;
}

auto highest_bond_order_type(const features::TopologyFeatures& topology,
                             const std::size_t atom_index, const bool permissive) -> std::string {
    const auto highest = highest_bond_order_rank(topology, atom_index);

    // An atom without bonds, such as the oxygen of water without its hydrogens, falls back to
    // single-bonded parameters.
    if (permissive) {
        return std::to_string(std::max(1, highest - 1));
    }

    return std::to_string(highest);
}

auto bonded_elements_type(const features::TopologyFeatures& topology, const std::size_t atom_index)
    -> std::string {
    const auto& molecule = topology.molecule();
    std::vector<std::string_view> symbols;
    symbols.reserve(topology.degree(atom_index));

    for (const auto neighbor_index : topology.neighbor_indices(atom_index)) {
        symbols.push_back(core::element_symbol(molecule.atom(neighbor_index).atomic_number()));
    }

    std::ranges::sort(symbols);

    std::string type;

    for (const auto symbol : symbols) {
        type += symbol;
    }

    return type;
}

// An atom of a group pattern: its element (atomic number) and number of bonded atoms.
struct Site {
    int atomic_number;
    std::size_t neighbors;
};

constexpr auto carbon = 6;
constexpr auto nitrogen = 7;
constexpr auto oxygen = 8;
constexpr auto sulfur = 16;

constexpr Site terminal_oxygen{.atomic_number = oxygen, .neighbors = 1};
constexpr Site terminal_sulfur{.atomic_number = sulfur, .neighbors = 1};
constexpr Site trigonal_carbon{.atomic_number = carbon, .neighbors = 3};
constexpr Site tetrahedral_carbon{.atomic_number = carbon, .neighbors = 4};
constexpr Site trivalent_nitrogen{.atomic_number = nitrogen, .neighbors = 3};

// A member atom on a center that has exactly `count` such members.
struct GroupPattern {
    std::string_view name;
    Site member;
    Site center;
    std::size_t count;
};

// The charged forms of ionizable groups whose atoms have the same neighbour elements as common
// neutral ones. With explicit hydrogens the protonation state shows in the numbers of bonded
// atoms, so no drawing (bond orders, placement of formal charges) is consulted: a carboxylic acid
// has one terminal oxygen, carbonate three, neutral guanidine a nitrogen with two neighbours, and a
// thiol a sulfur with two; a thiocarbonyl sulfur sits on a carbon with three neighbours. The list
// can grow: an atom of a group that a parameter set has no entry for falls through to the entries
// behind, as before the group was named. Patterns do not overlap.
constexpr std::array group_patterns{
    GroupPattern{
        .name = "carboxylate", .member = terminal_oxygen, .center = trigonal_carbon, .count = 2},
    GroupPattern{
        .name = "guanidinium", .member = trivalent_nitrogen, .center = trigonal_carbon, .count = 3},
    GroupPattern{
        .name = "thiolate", .member = terminal_sulfur, .center = tetrahedral_carbon, .count = 1},
};

auto matches(const features::TopologyFeatures& topology, const std::size_t atom_index,
             const Site site) -> bool {
    return topology.molecule().atom(atom_index).atomic_number() == site.atomic_number &&
           topology.degree(atom_index) == site.neighbors;
}

// The group an atom is a member of; an atom in no group has no group type, so no group entry
// matches it.
auto ionizable_group_type(const features::TopologyFeatures& topology, const std::size_t atom_index)
    -> std::optional<std::string> {
    for (const auto& group : group_patterns) {
        if (!matches(topology, atom_index, group.member)) {
            continue;
        }
        for (const auto center : topology.neighbor_indices(atom_index)) {
            if (!matches(topology, center, group.center)) {
                continue;
            }
            const auto members = std::ranges::count_if(
                topology.neighbor_indices(center),
                [&](const std::size_t other) { return matches(topology, other, group.member); });
            if (static_cast<std::size_t>(members) == group.count) {
                return std::string{group.name};
            }
        }
    }
    return std::nullopt;
}

// The type of an atom under a classifier, or none when the classifier does not type the atom (the
// group classifier for an atom outside every group).
auto atom_type_for(const features::TopologyFeatures& topology, const std::size_t atom_index,
                   const AtomParameterClassificationKind classification, const bool permissive)
    -> std::optional<std::string> {
    switch (classification) {
    case AtomParameterClassificationKind::plain:
        return "*";

    case AtomParameterClassificationKind::highest_bond_order:
        return highest_bond_order_type(topology, atom_index, permissive);

    case AtomParameterClassificationKind::bonded_elements:
        return bonded_elements_type(topology, atom_index);

    case AtomParameterClassificationKind::bonded_count:
        return std::to_string(topology.degree(atom_index));

    case AtomParameterClassificationKind::ionizable_group:
        return ionizable_group_type(topology, atom_index);
    }

    throw std::logic_error{"unknown atom parameter classification"};
}

auto bond_type_for(const core::Molecule& molecule, const std::size_t bond_index,
                   const BondParameterClassificationKind classification, const bool permissive)
    -> std::string {
    switch (classification) {
    case BondParameterClassificationKind::plain:
        return "*";

    case BondParameterClassificationKind::bond_order:
        if (permissive) {
            return permissive_bond_order_type(molecule.bond(bond_index).order());
        }

        return std::to_string(core::bond_order_value(molecule.bond(bond_index).order()));

    case BondParameterClassificationKind::coordination:
        // Coordination keys describe coordination bonds, which matches_coordination_key handles.
        throw std::logic_error{"an ordinary bond has no coordination type"};
    }

    throw std::logic_error{"unknown bond parameter classification"};
}

auto matches_atom_key(const features::TopologyFeatures& topology, const std::size_t atom_index,
                      const AtomParameterKey& key, const bool permissive) -> bool {
    const auto& atom = topology.molecule().atom(atom_index);

    if (key.atomic_number != 0 && key.atomic_number != atom.atomic_number()) {
        return false;
    }

    const auto type = atom_type_for(topology, atom_index, key.classification, permissive);
    return type && key.type == *type;
}

// Whether the atoms of a pair match the two atom keys of a bond key, in either order.
auto matches_endpoints(const features::TopologyFeatures& topology,
                       const std::size_t first_atom_index, const std::size_t second_atom_index,
                       const BondParameterKey& key, const bool permissive) -> bool {
    return (matches_atom_key(topology, first_atom_index, key.first_atom, permissive) &&
            matches_atom_key(topology, second_atom_index, key.second_atom, permissive)) ||
           (matches_atom_key(topology, first_atom_index, key.second_atom, permissive) &&
            matches_atom_key(topology, second_atom_index, key.first_atom, permissive));
}

// A coordination bond matches only a key with the coordination classifier and the type "*", as a
// plain key matches only with "*"; its atom keys are matched on the bonds alone, as for any atom.
auto matches_coordination_key(const features::TopologyFeatures& topology,
                              const std::size_t coordination_index, const BondParameterKey& key,
                              const bool permissive) -> bool {
    if (key.bond.classification != BondParameterClassificationKind::coordination ||
        key.bond.type != "*") {
        return false;
    }
    const auto& link = topology.molecule().coordination_bonds()[coordination_index];
    return matches_endpoints(topology, link.first_atom_index(), link.second_atom_index(), key,
                             permissive);
}

// An ordinary bond never matches a key with the coordination classifier.
auto matches_bond_key(const features::TopologyFeatures& topology, const std::size_t bond_index,
                      const BondParameterKey& key, const bool permissive) -> bool {
    if (key.bond.classification == BondParameterClassificationKind::coordination) {
        return false;
    }
    const auto& molecule = topology.molecule();
    const auto& bond = molecule.bond(bond_index);

    if (!matches_endpoints(topology, bond.first_atom_index(), bond.second_atom_index(), key,
                           permissive)) {
        return false;
    }

    return key.bond.type ==
           bond_type_for(molecule, bond_index, key.bond.classification, permissive);
}

template <typename Parameters, typename Matches>
auto find_entry(const Parameters& parameters, const ClassificationOptions& options, Matches matches)
    -> std::optional<std::size_t> {
    const auto scan = [&](const bool permissive) -> std::optional<std::size_t> {
        for (std::size_t entry_index = 0; entry_index < parameters.size(); ++entry_index) {
            if (matches(parameters[entry_index].key, permissive)) {
                return entry_index;
            }
        }
        return std::nullopt;
    };
    auto match = scan(false);

    if (!match && options.parameter_matching == ParameterMatching::permissive) {
        match = scan(true);
    }

    return match;
}

} // namespace

namespace detail {

auto atom_key_less(const AtomParameterKey& first, const AtomParameterKey& second) -> bool {
    return std::tie(first.atomic_number, first.classification, first.type) <
           std::tie(second.atomic_number, second.classification, second.type);
}

auto atom_type_key(const features::TopologyFeatures& topology, const std::size_t atom_index,
                   const AtomParameterClassificationKind classification)
    -> std::optional<AtomParameterKey> {
    auto type = atom_type_for(topology, atom_index, classification, false);
    if (!type) {
        return std::nullopt;
    }
    return AtomParameterKey{.atomic_number = topology.molecule().atom(atom_index).atomic_number(),
                            .classification = classification,
                            .type = std::move(*type)};
}

auto bond_type_key(const features::TopologyFeatures& topology, const std::size_t bond_index,
                   const AtomParameterClassificationKind atom_classification,
                   const BondParameterClassificationKind bond_classification) -> BondParameterKey {
    const auto& molecule = topology.molecule();
    const auto& bond = molecule.bond(bond_index);
    auto lower = atom_type_key(topology, bond.first_atom_index(), atom_classification);
    auto upper = atom_type_key(topology, bond.second_atom_index(), atom_classification);
    if (!lower || !upper) {
        throw std::logic_error{"bond endpoints need a classifier that types every atom"};
    }
    if (atom_key_less(*upper, *lower)) {
        std::swap(lower, upper);
    }
    return {.first_atom = std::move(*lower),
            .second_atom = std::move(*upper),
            .bond = {.classification = bond_classification,
                     .type = bond_type_for(molecule, bond_index, bond_classification, false)}};
}

} // namespace detail

auto try_classify_parameters(const features::TopologyFeatures& topology,
                             const ParameterSet& parameters, const ClassificationOptions& options)
    -> ClassificationResult {
    const auto& molecule = topology.molecule();
    std::vector<ClassificationIssue> issues;
    std::vector<std::size_t> atom_indices;
    std::vector<std::size_t> bond_indices;

    if (!parameters.atom().empty()) {
        atom_indices.reserve(molecule.atom_count());

        for (std::size_t atom_index = 0; atom_index < molecule.atom_count(); ++atom_index) {
            const auto match =
                find_entry(parameters.atom(), options,
                           [&](const AtomParameterKey& key, const bool permissive) {
                               return matches_atom_key(topology, atom_index, key, permissive);
                           });

            if (!match) {
                issues.push_back(ClassificationIssue{
                    .kind = ClassificationIssueKind::missing_atom_parameter,
                    .message = "no atom parameter matches " +
                               core::detail::atom_description(molecule, atom_index),
                    .location = {.atom_index = atom_index, .atom_indices = {atom_index}}});
                continue;
            }

            atom_indices.push_back(*match);
        }
    }

    if (!parameters.bond().empty()) {
        bond_indices.reserve(molecule.bond_count());

        for (std::size_t bond_index = 0; bond_index < molecule.bond_count(); ++bond_index) {
            const auto match =
                find_entry(parameters.bond(), options,
                           [&](const BondParameterKey& key, const bool permissive) {
                               return matches_bond_key(topology, bond_index, key, permissive);
                           });

            if (!match) {
                issues.push_back(ClassificationIssue{
                    .kind = ClassificationIssueKind::missing_bond_parameter,
                    .message = "no bond parameter matches " +
                               core::detail::bond_description(molecule, bond_index),
                    .location = {.bond_index = bond_index, .bond_indices = {bond_index}}});
                continue;
            }

            bond_indices.push_back(*match);
        }
    }

    if (!issues.empty()) {
        return ClassificationResult{std::move(issues)};
    }

    // A coordination bond without a matching entry is not a missing parameter: it is left out of
    // the methods that use coordination bonds.
    auto coordination_indices = std::vector<std::optional<std::size_t>>{};
    const auto has_coordination_entries =
        std::ranges::any_of(parameters.bond().entries(), [](const BondParameterEntry& entry) {
            return entry.key.bond.classification == BondParameterClassificationKind::coordination;
        });
    if (has_coordination_entries && molecule.coordination_bond_count() > 0) {
        coordination_indices.reserve(molecule.coordination_bond_count());
        for (std::size_t index = 0; index < molecule.coordination_bond_count(); ++index) {
            coordination_indices.push_back(
                find_entry(parameters.bond(), options,
                           [&](const BondParameterKey& key, const bool permissive) {
                               return matches_coordination_key(topology, index, key, permissive);
                           }));
        }
        if (std::ranges::none_of(coordination_indices,
                                 [](const auto& entry) { return entry.has_value(); })) {
            coordination_indices.clear();
        }
    }

    auto classification = ParameterClassification{
        AtomParameterClassification{std::move(atom_indices)},
        BondParameterClassification{std::move(bond_indices)},
        CoordinationParameterClassification{std::move(coordination_indices)}};

    validate_parameter_classification(molecule, parameters, classification);

    return ClassificationResult{std::move(classification)};
}

auto classify_parameters(const features::TopologyFeatures& topology, const ParameterSet& parameters,
                         const ClassificationOptions& options) -> ParameterClassification {
    const auto result = try_classify_parameters(topology, parameters, options);

    if (!result) {
        throw std::invalid_argument{"parameter set '" + std::string{parameters.id()} +
                                    "': " + result.issues().front().message};
    }

    return result.classification();
}

} // namespace chargefw::parameters

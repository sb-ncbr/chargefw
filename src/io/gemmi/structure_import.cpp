#include "structure_import.h"

#include "bonds.h"
#include "selection.h"

#include "io/component.h"
#include "io/imported_records.h"

#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/position.h>
#include <chargefw/io/component_dictionary.h>
#include <chargefw/io/parse_error.h>

#include <algorithm>
#include <cstddef>
#include <format>
#include <iterator>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace chargefw::io::gemmi::structure_import {
namespace {

struct ModelAtoms {
    std::vector<core::Atom> atoms;
    std::vector<core::Position> positions;
};

[[nodiscard]] auto components(const selection::SelectedModel& model,
                              const std::span<const std::size_t> order)
    -> std::vector<SourceComponentInstance> {
    auto old_to_new = std::vector<std::size_t>(order.size());
    for (std::size_t index = 0; index < order.size(); ++index) {
        old_to_new[order[index]] = index;
    }
    std::vector<SourceComponentInstance> result;
    for (const auto& residue : model.residues()) {
        SourceComponentInstance instance{.component_id = std::string{residue.component().name},
                                         .atom_indices = {}};
        for (const auto& atom : residue.atoms) {
            const auto old_index = atom.index;
            if (old_index >= old_to_new.size()) {
                throw std::logic_error{"selected residue has an invalid atom index"};
            }
            const auto atom_index = old_to_new[old_index];
            instance.atom_indices.push_back(atom_index);
        }
        if (!instance.atom_indices.empty()) {
            std::ranges::sort(instance.atom_indices);
            result.push_back(std::move(instance));
        }
    }
    std::ranges::sort(result, {},
                      [](const auto& instance) { return instance.atom_indices.front(); });
    return result;
}

[[nodiscard]] auto source_order(const std::span<const SourceAtomReference> references)
    -> std::vector<std::size_t> {
    auto result = std::vector<std::size_t>(references.size());
    // Intentionally not std::ranges::iota, which Apple's libc++ lacks (see "Platforms" in
    // DEVELOPMENT.md).
    // NOLINTNEXTLINE(modernize-use-ranges)
    std::iota(result.begin(), result.end(), std::size_t{0});
    std::ranges::sort(result, {}, [&](const auto index) { return references[index].position; });
    for (std::size_t index = 1; index < result.size(); ++index) {
        if (references[result[index - 1]].position == references[result[index]].position) {
            throw std::logic_error{"structural source mapping contains duplicate atom positions"};
        }
    }
    return result;
}

template <typename T>
[[nodiscard]] auto reordered(std::vector<T> values, const std::span<const std::size_t> order)
    -> std::vector<T> {
    if (values.size() != order.size()) {
        throw std::logic_error{"structural source mapping size does not match selected atoms"};
    }
    auto result = std::vector<T>{};
    result.reserve(values.size());
    for (const auto index : order) {
        if (index >= values.size()) {
            throw std::logic_error{"structural source mapping contains an invalid atom index"};
        }
        result.push_back(std::move(values[index]));
    }
    return result;
}

[[nodiscard]] auto import_reference(const selection::SelectedModel& model) -> ModelAtoms {
    ModelAtoms result;
    result.atoms.reserve(model.atoms().size());
    result.positions.reserve(model.atoms().size());

    for (const auto* atom : model.atoms()) {
        const auto atomic_number = atom->element.atomic_number();
        if (atomic_number <= 0) {
            throw ParseError{ParseErrorKind::malformed,
                             "structural atom '" + atom->name + "' has no known element",
                             {}};
        }

        result.atoms.emplace_back(atomic_number, atom->charge, atom->name);
        result.positions.push_back(
            core::Position{.x = atom->pos.x, .y = atom->pos.y, .z = atom->pos.z});
    }

    if (result.atoms.empty()) {
        throw ParseError{
            ParseErrorKind::no_records, "structural model contains no selected atoms", {}};
    }

    return result;
}

// Reuses the first model's labels where a later model's are equal, alternate location included.
void share_equal_labels(const std::span<SourceAtomReference> sites,
                        const std::span<const SourceAtomReference> first_sites) {
    for (std::size_t index = 0; index < sites.size(); ++index) {
        auto& labels = sites[index].structural_labels;
        const auto& first = first_sites[index].structural_labels;
        if (labels != nullptr && first != nullptr && *labels == *first) {
            labels = first;
        }
    }
}

[[nodiscard]] auto conformer_positions(const selection::SelectedModel& model,
                                       const std::span<const core::Atom> reference,
                                       const std::span<const SourceAtomReference> reference_mapping,
                                       const std::span<const SourceAtomReference> source_mapping,
                                       const std::span<const std::size_t> order)
    -> std::vector<core::Position> {
    if (reference.size() != model.atoms().size() || reference.size() != reference_mapping.size() ||
        reference.size() != source_mapping.size() || reference.size() != order.size()) {
        throw ParseError{ParseErrorKind::inconsistent_models,
                         "structural models do not contain the same selected atom sequence",
                         {}};
    }

    std::vector<core::Position> positions;
    positions.reserve(reference.size());
    for (std::size_t index = 0; index < reference.size(); ++index) {
        const auto source_index = order[index];
        if (source_index >= model.atoms().size()) {
            throw std::logic_error{"structural source mapping contains an invalid atom index"};
        }
        const auto& source = *model.atoms()[source_index];
        if (reference[index].atomic_number() != source.element.atomic_number() ||
            reference[index].formal_charge() != source.charge ||
            reference[index].name() != source.name) {
            throw ParseError{ParseErrorKind::inconsistent_models,
                             "structural models do not contain the same selected atom sequence",
                             {}};
        }

        const auto& reference_labels = reference_mapping[index].structural_labels;
        const auto& source_labels = source_mapping[index].structural_labels;
        const auto same_hierarchy = [&] {
            if (reference_labels == nullptr || source_labels == nullptr) {
                return (reference_labels == nullptr) == (source_labels == nullptr);
            }
            const auto& first = *reference_labels;
            const auto& second = *source_labels;
            return first.author.atom == second.author.atom &&
                   first.author.residue == second.author.residue &&
                   first.author.chain == second.author.chain &&
                   first.author.sequence == second.author.sequence &&
                   first.label.atom == second.label.atom &&
                   first.label.residue == second.label.residue &&
                   first.label.chain == second.label.chain &&
                   first.label.sequence == second.label.sequence && first.entity == second.entity &&
                   first.insertion_code == second.insertion_code && first.segment == second.segment;
        }();
        if (!same_hierarchy) {
            throw ParseError{
                ParseErrorKind::inconsistent_models,
                "structural models do not contain the same selected atom identity at atom " +
                    std::to_string(index),
                {}};
        }

        positions.push_back(
            core::Position{.x = source.pos.x, .y = source.pos.y, .z = source.pos.z});
    }

    return positions;
}

[[nodiscard]] auto remap_bonds(std::vector<core::Bond> bonds,
                               const std::span<const std::size_t> order)
    -> std::vector<core::Bond> {
    auto old_to_new = std::vector<std::size_t>(order.size());
    for (std::size_t new_index = 0; new_index < order.size(); ++new_index) {
        old_to_new[order[new_index]] = new_index;
    }
    for (auto& bond : bonds) {
        if (bond.first_atom_index() >= old_to_new.size() ||
            bond.second_atom_index() >= old_to_new.size()) {
            throw std::logic_error{"structural bond endpoint is outside selected atom mapping"};
        }
        bond = core::Bond{old_to_new[bond.first_atom_index()], old_to_new[bond.second_atom_index()],
                          bond.order()};
    }
    return bonds;
}

[[nodiscard]] auto remap_coordination_bonds(std::vector<core::CoordinationBond> links,
                                            const std::span<const std::size_t> order)
    -> std::vector<core::CoordinationBond> {
    if (links.empty()) {
        return links;
    }
    auto old_to_new = std::vector<std::size_t>(order.size());
    for (std::size_t new_index = 0; new_index < order.size(); ++new_index) {
        old_to_new[order[new_index]] = new_index;
    }
    for (auto& link : links) {
        if (link.first_atom_index() >= old_to_new.size() ||
            link.second_atom_index() >= old_to_new.size()) {
            throw std::logic_error{
                "structural coordination endpoint is outside selected atom mapping"};
        }
        link = core::CoordinationBond{old_to_new[link.first_atom_index()],
                                      old_to_new[link.second_atom_index()]};
    }
    return links;
}

// Names a residue as "MSE A 1" and its listed atoms as "(SE, CE)". The residue and atom names are
// the label-first names that templates and component bonds are matched by.
[[nodiscard]] auto describe_residue(const SourceComponentInstance& component,
                                    const std::span<const std::size_t> listed_atoms,
                                    const std::span<const SourceAtomReference> atoms)
    -> std::string {
    constexpr std::size_t listed_atom_limit = 4;
    const auto& labels = atoms[component.atom_indices.front()].structural_labels;
    auto result =
        labels
            ? detail::residue_description(
                  component.component_id,
                  detail::first_known_label(labels->author.chain, labels->label.chain, "?"),
                  detail::first_known_label(labels->author.sequence, labels->label.sequence, "?"),
                  labels->insertion_code.value_or(""))
            : component.component_id;
    result += " (";
    for (std::size_t index = 0; index < listed_atoms.size() && index < listed_atom_limit; ++index) {
        if (index > 0) {
            result += ", ";
        }
        result +=
            detail::canonical_atom_name(atoms[listed_atoms[index]].structural_labels.get(), "?");
    }
    result += listed_atoms.size() > listed_atom_limit ? ", ...)" : ")";
    return result;
}

// Reports atoms without any bond in residues of two or more atoms: a single-atom residue, such as
// an ion, is unbonded by design, but an unbonded atom in a larger residue usually means that no
// source supplied its bonds. `dictionary` is the component dictionary that was one of the sources
// under `bond_strategy`, if any.
[[nodiscard]] auto unbonded_residue_atoms(const std::span<const core::Bond> bonds,
                                          const std::span<const SourceComponentInstance> components,
                                          const std::span<const SourceAtomReference> atoms,
                                          const BondStrategy bond_strategy,
                                          const ComponentDictionary* const dictionary)
    -> std::optional<ImportIssue> {
    constexpr std::size_t listed_residue_limit = 3;
    auto bonded = std::vector<bool>(atoms.size(), false);
    for (const auto& bond : bonds) {
        bonded[bond.first_atom_index()] = true;
        bonded[bond.second_atom_index()] = true;
    }

    std::size_t residue_count = 0;
    std::vector<std::string> examples;
    auto all_unbonded = std::vector<std::size_t>{};
    for (const auto& component : components) {
        if (component.atom_indices.size() < 2) {
            continue;
        }
        auto unbonded = std::vector<std::size_t>{};
        std::ranges::copy_if(component.atom_indices, std::back_inserter(unbonded),
                             [&bonded](const std::size_t atom) { return !bonded[atom]; });
        if (unbonded.empty()) {
            continue;
        }
        all_unbonded.insert(all_unbonded.end(), unbonded.begin(), unbonded.end());
        ++residue_count;
        if (examples.size() < listed_residue_limit) {
            examples.push_back(describe_residue(component, unbonded, atoms));
        }
    }
    if (all_unbonded.empty()) {
        return std::nullopt;
    }
    const auto atom_count = all_unbonded.size();
    // The first atom of the first residue the message lists.
    const auto named_atom = all_unbonded.front();
    std::ranges::sort(all_unbonded);

    auto message =
        std::format("{} {} in {} {} {} no bonds, for example ", atom_count,
                    atom_count == 1 ? "atom" : "atoms", residue_count,
                    residue_count == 1 ? "residue" : "residues", atom_count == 1 ? "has" : "have");
    for (std::size_t index = 0; index < examples.size(); ++index) {
        message += (index == 0 ? "" : ", ") + examples[index];
    }
    // What was read, not why: which sources could have bonded an atom depends on the strategy.
    message += atom_count == 1 ? ": no bond was assigned to it with bonds="
                               : ": no bond was assigned to them with bonds=";
    message += ::chargefw::io::to_string(bond_strategy);
    if (dictionary != nullptr) {
        message += " and the component dictionary " + dictionary->version();
    }
    return ImportIssue{
        .kind = ImportIssueKind::unbonded_residue_atoms,
        .message = std::move(message),
        .line = std::nullopt,
        .location = {.atom_index = named_atom, .atom_indices = std::move(all_unbonded)}};
}

[[nodiscard]] auto bond_orders_unknown(std::vector<std::size_t> indices,
                                       const std::span<const core::Bond> bonds,
                                       const MoleculeImportMetadata& metadata) -> ImportIssue {
    auto affected = std::vector<bool>(metadata.atoms.size());
    for (const auto index : indices) {
        affected[bonds[index].first_atom_index()] = true;
        affected[bonds[index].second_atom_index()] = true;
    }

    auto message =
        std::format("PDB CONECT gives connectivity but not bond orders: ChargeFW read {} "
                    "intra-residue {} non-hydrogen atoms as single, for example in ",
                    indices.size(), indices.size() == 1 ? "bond between" : "bonds between");
    constexpr std::size_t example_limit = 3;
    std::size_t examples = 0;
    for (const auto& component : metadata.components) {
        auto atoms = std::vector<std::size_t>{};
        std::ranges::copy_if(component.atom_indices, std::back_inserter(atoms),
                             [&](const auto index) { return affected[index]; });
        if (!atoms.empty()) {
            if (examples > 0) {
                message += ", ";
            }
            message += describe_residue(component, atoms, metadata.atoms);
            if (++examples == example_limit) {
                break;
            }
        }
    }
    return {.kind = ImportIssueKind::bond_orders_unknown,
            .message = std::move(message),
            .line = std::nullopt,
            .location = {.bond_indices = std::move(indices)}};
}

} // namespace

auto make_record(const ::gemmi::Structure& structure,
                 const std::span<const selection::SelectedModel> selected_models,
                 MoleculeRecordIdentity identity, const RecordSelection selection,
                 const BondStrategy bond_strategy, const ComponentDictionary* const dictionary,
                 const ConformerSelection conformer_selection,
                 ::chargefw::io::gemmi::bonds::ExplicitBonds explicit_bonds, std::string name,
                 const MolecularSourceFormat format, std::vector<SourceModelMapping> source_models,
                 const SourceConnectivity source_connectivity) -> ImportedMoleculeRecord {
    if (structure.models.empty()) {
        throw std::logic_error{"structural input contains no models"};
    }

    const auto retained_model_count =
        conformer_selection == ConformerSelection::all ? structure.models.size() : std::size_t{1};
    if (selected_models.size() != retained_model_count) {
        throw std::logic_error{"structural selection does not match retained models"};
    }

    const auto& selected_model = selected_models.front();
    auto first = import_reference(selected_model);
    if (source_models.size() != retained_model_count || source_models.empty() ||
        source_models.front().conformer.sites.size() != first.atoms.size()) {
        throw std::logic_error{"structural source mapping does not match selected models"};
    }

    auto source_orders = std::vector<std::vector<std::size_t>>{};
    source_orders.reserve(source_models.size());
    for (auto& source_model : source_models) {
        auto order = source_order(source_model.conformer.sites);
        source_model.conformer.sites = reordered(std::move(source_model.conformer.sites), order);
        source_orders.push_back(std::move(order));
    }
    first.atoms = reordered(std::move(first.atoms), source_orders.front());
    first.positions = reordered(std::move(first.positions), source_orders.front());
    auto component_instances = components(selected_model, source_orders.front());

    std::vector<core::Conformer> conformers;
    conformers.reserve(retained_model_count);
    conformers.emplace_back(std::move(first.positions),
                            std::to_string(structure.models.front().num));

    for (std::size_t index = 1;
         index < structure.models.size() && conformer_selection == ConformerSelection::all;
         ++index) {
        const auto model_components = components(selected_models[index], source_orders[index]);
        if (model_components != component_instances) {
            throw ParseError{
                ParseErrorKind::inconsistent_models,
                "structural models do not contain the same selected component instances",
                {}};
        }
        auto positions = conformer_positions(
            selected_models[index], first.atoms, source_models.front().conformer.sites,
            source_models[index].conformer.sites, source_orders[index]);
        share_equal_labels(source_models[index].conformer.sites,
                           source_models.front().conformer.sites);
        conformers.emplace_back(std::move(positions), std::to_string(structure.models[index].num));
    }

    // The dictionary is one of the sources of bonds only under these two strategies.
    const auto* const consulted_dictionary =
        bond_strategy == BondStrategy::templates || bond_strategy == BondStrategy::hybrid
            ? dictionary
            : nullptr;
    const auto skipped_symmetry_connections = explicit_bonds.skipped_symmetry_connections;
    auto aromatic_bonds = std::move(explicit_bonds.aromatic_bonds);
    auto assignment = ::chargefw::io::gemmi::bonds::assign(selected_model, bond_strategy,
                                                           dictionary, std::move(explicit_bonds));
    auto bonds = remap_bonds(std::move(assignment.bonds), source_orders.front());
    auto coordination_bonds =
        remap_coordination_bonds(std::move(assignment.coordination_bonds), source_orders.front());

    auto atom_references = source_models.front().conformer.sites;
    auto conformer_references = std::vector<SourceConformerReference>{};
    conformer_references.reserve(source_models.size());
    for (auto& source_model : source_models) {
        conformer_references.push_back(std::move(source_model.conformer));
    }
    auto metadata = MoleculeImportMetadata{
        .format = format,
        .atoms = std::move(atom_references),
        .conformers = std::move(conformer_references),
        .policy = {.selection = std::string{::chargefw::io::to_string(selection)},
                   .alternate_locations = "first-source-order",
                   .conformers = std::string{::chargefw::io::to_string(conformer_selection)},
                   .bonds = std::string{::chargefw::io::to_string(bond_strategy)},
                   .components = consulted_dictionary != nullptr
                                     ? std::optional{consulted_dictionary->version()}
                                     : std::nullopt},
        .source_connectivity = source_connectivity,
        .components = std::move(component_instances),
    };

    auto issues = std::vector<ImportIssue>{};
    if (!assignment.unknown_order_indices.empty()) {
        issues.push_back(
            bond_orders_unknown(std::move(assignment.unknown_order_indices), bonds, metadata));
    }
    if (bond_strategy != BondStrategy::none) {
        if (auto diagnostic = unbonded_residue_atoms(bonds, metadata.components, metadata.atoms,
                                                     bond_strategy, consulted_dictionary)) {
            issues.push_back(std::move(*diagnostic));
        }
    }
    if (assignment.dictionary_issue) {
        issues.push_back(std::move(*assignment.dictionary_issue));
    }
    if (!aromatic_bonds.empty()) {
        issues.push_back(io::aromatic_bonds_issue(std::move(aromatic_bonds)));
    }
    if (skipped_symmetry_connections > 0) {
        issues.push_back(
            ::chargefw::io::gemmi::bonds::symmetry_connections_issue(skipped_symmetry_connections));
    }

    return io::make_record(std::move(first.atoms), std::move(bonds), std::move(conformers),
                           std::move(identity), std::move(name), std::move(issues),
                           std::move(metadata), std::move(coordination_bonds));
}

} // namespace chargefw::io::gemmi::structure_import

#include <chargefw/features/spatial_fragment.h>

#include <chargefw/features/conformer_features.h>

#include "spatial_index.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::features {
namespace {

inline constexpr auto no_local_index = std::numeric_limits<std::size_t>::max();

auto validate_radius(const double radius) -> void {
    if (!std::isfinite(radius) || radius <= 0.0) {
        throw std::invalid_argument{"fragment radius must be finite and strictly positive"};
    }
}

} // namespace

class SpatialFragmentBuilder::SpatialIndex : public detail::ConformerSpatialIndex {
  public:
    using ConformerSpatialIndex::ConformerSpatialIndex;
};

SpatialFragment::SpatialFragment(core::Molecule molecule,
                                 std::vector<std::size_t> local_to_source_atom_indices,
                                 std::vector<std::size_t> local_to_source_bond_indices,
                                 std::vector<std::size_t> local_to_source_coordination_indices,
                                 const std::size_t center_local_atom_index,
                                 const std::size_t source_conformer_index)
    : molecule_{std::move(molecule)},
      local_to_source_atom_indices_{std::move(local_to_source_atom_indices)},
      local_to_source_bond_indices_{std::move(local_to_source_bond_indices)},
      local_to_source_coordination_indices_{std::move(local_to_source_coordination_indices)},
      center_local_atom_index_{center_local_atom_index},
      source_conformer_index_{source_conformer_index} {}

auto SpatialFragment::molecule() const noexcept -> const core::Molecule& {
    return molecule_;
}

auto SpatialFragment::source_conformer_index() const noexcept -> std::size_t {
    return source_conformer_index_;
}

auto SpatialFragment::center_local_atom_index() const noexcept -> std::size_t {
    return center_local_atom_index_;
}

auto SpatialFragment::local_to_source_atom_indices() const noexcept
    -> std::span<const std::size_t> {
    return local_to_source_atom_indices_;
}

auto SpatialFragment::local_to_source_bond_indices() const noexcept
    -> std::span<const std::size_t> {
    return local_to_source_bond_indices_;
}

auto SpatialFragment::local_to_source_coordination_indices() const noexcept
    -> std::span<const std::size_t> {
    return local_to_source_coordination_indices_;
}

SpatialFragmentBuilder::SpatialFragmentBuilder(const PreparedMolecule& source,
                                               const ConformerFeatures& geometry)
    : source_{&source}, geometry_{&geometry} {
    if (std::addressof(geometry.molecule()) != std::addressof(source.molecule())) {
        throw std::invalid_argument{"fragment geometry must refer to the source molecule"};
    }
    spatial_index_ = std::make_unique<SpatialIndex>(geometry);

    const auto links = source.molecule().coordination_bonds();
    coordination_by_first_atom_.reserve(links.size());
    for (std::size_t index = 0; index < links.size(); ++index) {
        coordination_by_first_atom_.emplace_back(links[index].first_atom_index(), index);
    }
    std::ranges::sort(coordination_by_first_atom_);
}

SpatialFragmentBuilder::~SpatialFragmentBuilder() = default;

auto SpatialFragmentBuilder::atom_indices_within(const std::size_t center_atom_index,
                                                 const double radius) const
    -> std::vector<std::size_t> {
    validate_radius(radius);

    auto atom_indices = std::vector<std::size_t>{};
    spatial_index_->neighbor_indices_within(geometry_->position(center_atom_index), radius,
                                            atom_indices);
    std::ranges::sort(atom_indices);
    return atom_indices;
}

auto SpatialFragmentBuilder::build(const std::size_t center_atom_index, const double radius) const
    -> SpatialFragment {
    const auto& molecule = source_->molecule();
    const auto& topology = source_->topology();
    const auto& geometry = *geometry_;

    auto selected_source_atom_indices = atom_indices_within(center_atom_index, radius);
    // Local atoms follow sorted source order, so a source index maps to its local position by
    // binary search. This keeps fragment construction proportional to the fragment size.
    const auto local_index_of = [&](const std::size_t source_index) -> std::size_t {
        const auto found = std::ranges::lower_bound(selected_source_atom_indices, source_index);
        return found != selected_source_atom_indices.end() && *found == source_index
                   ? static_cast<std::size_t>(found - selected_source_atom_indices.begin())
                   : no_local_index;
    };

    std::vector<core::Atom> atoms;
    std::vector<core::Position> positions;
    atoms.reserve(selected_source_atom_indices.size());
    positions.reserve(selected_source_atom_indices.size());

    auto center_local_atom_index = no_local_index;
    for (std::size_t local_index = 0; local_index < selected_source_atom_indices.size();
         ++local_index) {
        const auto source_index = selected_source_atom_indices[local_index];
        const auto& source_atom = molecule.atom(source_index);
        atoms.emplace_back(source_atom.atomic_number(), source_atom.formal_charge(),
                           std::string{source_atom.name()});
        positions.push_back(geometry.position(source_index));

        if (source_index == center_atom_index) {
            center_local_atom_index = local_index;
        }
    }

    // Each bond with both atoms selected appears in the incident lists of both atoms; keep it once.
    // Sorting restores source bond order.
    std::vector<std::size_t> local_to_source_bond_indices;
    for (const auto source_index : selected_source_atom_indices) {
        for (const auto source_bond_index : topology.incident_bond_indices(source_index)) {
            const auto& source_bond = molecule.bond(source_bond_index);
            const auto other_index = source_bond.first_atom_index() == source_index
                                         ? source_bond.second_atom_index()
                                         : source_bond.first_atom_index();
            if (source_index < other_index && local_index_of(other_index) != no_local_index) {
                local_to_source_bond_indices.push_back(source_bond_index);
            }
        }
    }
    std::ranges::sort(local_to_source_bond_indices);

    std::vector<core::Bond> bonds;
    bonds.reserve(local_to_source_bond_indices.size());
    for (const auto source_bond_index : local_to_source_bond_indices) {
        const auto& source_bond = molecule.bond(source_bond_index);
        bonds.emplace_back(local_index_of(source_bond.first_atom_index()),
                           local_index_of(source_bond.second_atom_index()), source_bond.order());
    }

    // A coordination bond with both atoms selected is kept, whether or not a parameter set matches
    // it, as a bond is; one that crosses the boundary is cut, as a bond is.
    std::vector<std::size_t> local_to_source_coordination_indices;
    if (!coordination_by_first_atom_.empty()) {
        const auto source_links = molecule.coordination_bonds();
        for (const auto source_index : selected_source_atom_indices) {
            for (auto link = std::ranges::lower_bound(coordination_by_first_atom_,
                                                      std::pair{source_index, std::size_t{0}});
                 link != coordination_by_first_atom_.end() && link->first == source_index; ++link) {
                if (local_index_of(source_links[link->second].second_atom_index()) !=
                    no_local_index) {
                    local_to_source_coordination_indices.push_back(link->second);
                }
            }
        }
        std::ranges::sort(local_to_source_coordination_indices);
    }
    std::vector<core::CoordinationBond> coordination_bonds;
    coordination_bonds.reserve(local_to_source_coordination_indices.size());
    for (const auto source_link_index : local_to_source_coordination_indices) {
        const auto& source_link = molecule.coordination_bonds()[source_link_index];
        coordination_bonds.emplace_back(local_index_of(source_link.first_atom_index()),
                                        local_index_of(source_link.second_atom_index()));
    }

    std::vector<core::Conformer> conformers;
    conformers.emplace_back(std::move(positions),
                            std::string{molecule.conformer(geometry.conformer_index()).name()});
    return SpatialFragment{core::Molecule{std::move(atoms), std::move(bonds), std::move(conformers),
                                          std::string{molecule.name()},
                                          std::move(coordination_bonds)},
                           std::move(selected_source_atom_indices),
                           std::move(local_to_source_bond_indices),
                           std::move(local_to_source_coordination_indices),
                           center_local_atom_index,
                           geometry.conformer_index()};
}

} // namespace chargefw::features

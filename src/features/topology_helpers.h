#pragma once

#include <chargefw/core/bond.h>

#include <cstddef>
#include <span>
#include <vector>

namespace chargefw::features {

class TopologyFeatures;

auto all_pairs_bond_distances(const TopologyFeatures& topology) -> std::vector<std::vector<int>>;

auto connected_components(const TopologyFeatures& topology)
    -> std::vector<std::vector<std::size_t>>;

// The components when the extra links join atoms as well as the bonds; without extra links, the
// same components in the same order as connected_components(topology).
auto connected_components(const TopologyFeatures& topology,
                          std::span<const core::CoordinationBond> extra_links)
    -> std::vector<std::vector<std::size_t>>;

auto is_connected(const TopologyFeatures& topology) -> bool;

} // namespace chargefw::features

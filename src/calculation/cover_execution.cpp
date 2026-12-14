#include "calculation/cover_execution.h"

#include "calculation/parallel_for.h"
#include "calculation/reduced_execution.h"

#include <chargefw/charges/atomic_charges.h>
#include <chargefw/features/spatial_fragment.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>

namespace chargefw::calculation {
namespace {

// Atoms are assigned to pivots in source order, and each keeps its charge from the fragment around
// its pivot.
auto calculate_target(const detail::ReducedTarget& target, const std::span<double> values) -> void {
    struct WorkItem {
        std::size_t pivot_source_atom_index;
        std::size_t owned_count = 0;
    };

    const auto unassigned = std::numeric_limits<std::size_t>::max();
    auto owners = std::vector<std::size_t>(values.size(), unassigned);
    auto work_items = std::vector<WorkItem>{};
    for (std::size_t pivot_source_atom_index = 0; pivot_source_atom_index < values.size();
         ++pivot_source_atom_index) {
        if (owners[pivot_source_atom_index] != unassigned) {
            continue;
        }

        const auto work_item_index = work_items.size();
        work_items.push_back(WorkItem{.pivot_source_atom_index = pivot_source_atom_index});
        for (const auto source_atom_index : target.fragments.atom_indices_within(
                 pivot_source_atom_index, detail::cover_retained_radius)) {
            if (owners[source_atom_index] == unassigned) {
                owners[source_atom_index] = work_item_index;
                ++work_items.back().owned_count;
            }
        }

        if (owners[pivot_source_atom_index] != work_item_index) {
            throw std::logic_error{"cover pivot did not retain its source atom"};
        }
    }

    if (std::ranges::find(owners, unassigned) != owners.end()) {
        throw std::logic_error{"cover calculation left a source atom without an owner"};
    }

    ::chargefw::calculation::detail::progress_for_indexed(
        work_items.size(), target.max_threads, target.progress,
        [&](const std::size_t work_item_index) {
            const auto pivot_source_atom_index =
                work_items[work_item_index].pivot_source_atom_index;
            target.calculate_fragment(
                pivot_source_atom_index, [&](const features::SpatialFragment& fragment,
                                             const charges::AtomicCharges& fragment_charges) {
                    const auto local_to_source = fragment.local_to_source_atom_indices();
                    auto assigned_count = std::size_t{0};
                    for (std::size_t local_atom_index = 0;
                         local_atom_index < local_to_source.size(); ++local_atom_index) {
                        const auto source_atom_index = local_to_source[local_atom_index];
                        if (owners[source_atom_index] == work_item_index) {
                            values[source_atom_index] = fragment_charges[local_atom_index];
                            ++assigned_count;
                        }
                    }
                    if (assigned_count != work_items[work_item_index].owned_count) {
                        throw std::logic_error{
                            "cover fragment did not include every owned source atom"};
                    }
                });
        });
}

} // namespace

auto calculate_cover_charges(const methods::ApplicableMethod& selected,
                             const features::PreparedMoleculeCollection& molecules,
                             const ExecutionPolicy& policy, const std::size_t max_threads,
                             const CalculationObserver& observer,
                             const detail::FixedChargePartition* fixed_charge_partition)
    -> charges::ChargeSet {
    return detail::calculate_reduced_charges(ExecutionMode::cover, selected, molecules, policy,
                                             max_threads, observer, fixed_charge_partition,
                                             calculate_target);
}

} // namespace chargefw::calculation

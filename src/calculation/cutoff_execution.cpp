#include "calculation/cutoff_execution.h"
#include "calculation/parallel_for.h"
#include "calculation/reduced_execution.h"

#include <chargefw/charges/atomic_charges.h>
#include <chargefw/features/spatial_fragment.h>

#include <cstddef>
#include <span>

namespace chargefw::calculation {
namespace {

// Each atom keeps its charge from the fragment around it.
auto calculate_target(const detail::ReducedTarget& target, const std::span<double> values) -> void {
    ::chargefw::calculation::detail::progress_for_indexed(
        values.size(), target.max_threads, target.progress,
        [&](const std::size_t center_source_atom_index) {
            target.calculate_fragment(center_source_atom_index,
                                      [&](const features::SpatialFragment& fragment,
                                          const charges::AtomicCharges& fragment_charges) {
                                          values[center_source_atom_index] =
                                              fragment_charges[fragment.center_local_atom_index()];
                                      });
        });
}

} // namespace

auto calculate_cutoff_charges(const methods::ApplicableMethod& selected,
                              const features::PreparedMoleculeCollection& molecules,
                              const ExecutionPolicy& policy, const std::size_t max_threads,
                              const CalculationObserver& observer,
                              const detail::FixedChargePartition* fixed_charge_partition)
    -> charges::ChargeSet {
    return detail::calculate_reduced_charges(ExecutionMode::cutoff, selected, molecules, policy,
                                             max_threads, observer, fixed_charge_partition,
                                             calculate_target);
}

} // namespace chargefw::calculation

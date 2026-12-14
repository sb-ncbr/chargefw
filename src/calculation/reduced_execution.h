#pragma once

#include "calculation/fixed_charge_partition.h"
#include "calculation/fragment_failure.h"
#include "methods/method_applicability.h"

#include <chargefw/calculation/execution_policy.h>
#include <chargefw/calculation/observer.h>
#include <chargefw/charges/atomic_charges.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/core/molecule.h>
#include <chargefw/features/prepared_molecule.h>
#include <chargefw/features/prepared_molecule_collection.h>
#include <chargefw/features/spatial_fragment.h>
#include <chargefw/methods/calculation_input.h>
#include <chargefw/methods/method_failure.h>
#include <chargefw/methods/method_requirements.h>
#include <chargefw/parameters/classification/parameter_classification.h>

#include <cstddef>
#include <exception>
#include <new>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::calculation::detail {

struct ProgressContext;

struct ReducedChargeContext {
    std::vector<double> reference_charges;
    std::vector<std::vector<std::size_t>> conservation_groups;
    // The method starts from the reference charges, so each fragment receives those of its atoms
    // and starts where full execution would.
    bool fragments_start_from_references = false;
};

// Projects whole-molecule parameter entry indices to an induced fragment without reclassification.
[[nodiscard]] auto project_classification(const parameters::ParameterClassification& source,
                                          const features::SpatialFragment& fragment)
    -> parameters::ParameterClassification;
[[nodiscard]] auto prepare_reduced_charge_context(
    const methods::ApplicableMethod& selected, const features::PreparedMolecule& source,
    const parameters::ParameterClassification* source_classification) -> ReducedChargeContext;
[[nodiscard]] auto fragment_target_charge(const ReducedChargeContext& context,
                                          const features::SpatialFragment& fragment) -> double;
// fixed_sources is borrowed and forwarded unchanged during the synchronous method call.
[[nodiscard]] auto calculate_fragment_charges(
    const methods::ApplicableMethod& selected,
    const parameters::ParameterClassification* source_classification,
    const features::SpatialFragment& fragment, const ReducedChargeContext& charge_context,
    std::span<const methods::FixedPointSource> fixed_sources = {}) -> charges::AtomicCharges;

// One conformer of one molecule in cutoff or cover execution, prepared once for all its fragments.
struct ReducedTarget {
    ExecutionMode mode;
    const methods::ApplicableMethod& selected;
    const parameters::ParameterClassification* classification;
    const ReducedChargeContext& charge_context;
    std::span<const methods::FixedPointSource> fixed_sources;
    const features::SpatialFragmentBuilder& fragments;
    double radius;
    // nullptr without fixed ions.
    const FixedChargePartitionTarget* partition_target;
    std::size_t max_threads;
    const ProgressContext& progress;

    // Builds the fragment around `center_atom_index`, calculates its charges, and passes both to
    // `retain`. A failure is reported for the center atom, numbered as in the input molecule.
    template <typename Retain>
    auto calculate_fragment(const std::size_t center_atom_index, Retain&& retain) const -> void {
        const auto original_atom_index = [&] {
            return partition_target == nullptr
                       ? center_atom_index
                       : partition_target->active_atom_indices.at(center_atom_index);
        };
        // A method failure keeps its kind and gets the atom; anything else is an error in
        // ChargeFW, described with the fragment. std::bad_alloc passes unchanged.
        try {
            const auto fragment = fragments.build(center_atom_index, radius);
            std::forward<Retain>(retain)(
                fragment, calculate_fragment_charges(selected, classification, fragment,
                                                     charge_context, fixed_sources));
        } catch (const methods::MethodFailure& error) {
            throw FragmentFailure{error, original_atom_index()};
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            throw std::logic_error{std::string{to_string(mode)} + " fragment around source atom " +
                                   std::to_string(original_atom_index() + 1) +
                                   " failed: " + error.what()};
        }
    }
};

// Stores in `values` the charges that the algorithm keeps from the target's fragments, one per
// atom. Charge conservation follows.
using ReducedTargetCalculator = auto (*)(const ReducedTarget& target, std::span<double> values)
    -> void;

[[nodiscard]] auto
calculate_reduced_charges(const ExecutionMode mode, const methods::ApplicableMethod& selected,
                          const features::PreparedMoleculeCollection& molecules,
                          const ExecutionPolicy& policy, const std::size_t max_threads,
                          const CalculationObserver& observer,
                          const FixedChargePartition* fixed_charge_partition,
                          ReducedTargetCalculator calculate_target) -> charges::ChargeSet;

} // namespace chargefw::calculation::detail

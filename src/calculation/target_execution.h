#pragma once

#include "calculation/fixed_ion_partition.h"
#include "core/diagnostic_description.h"
#include "methods/method_applicability.h"

#include <chargefw/calculation/calculation.h>
#include <chargefw/calculation/execution_policy.h>
#include <chargefw/calculation/observer.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/features/prepared_molecule_collection.h>
#include <chargefw/methods/method.h>
#include <chargefw/methods/method_failure.h>

#include <cstddef>
#include <exception>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::calculation::detail {

struct CalculationTarget {
    std::size_t molecule_index;
    std::optional<std::size_t> conformer_index;
};

[[nodiscard]] inline auto make_target_failure_message(const methods::ApplicableMethod& selected,
                                                      const features::PreparedMolecule& molecule,
                                                      const CalculationTarget& target,
                                                      const std::exception& error) -> std::string {
    return "method '" + std::string{selected.method->id()} + "', " +
           core::detail::issue_place(molecule.molecule(), target.molecule_index,
                                     target.conformer_index) +
           " failed: " + error.what();
}

// The failure of a method for a target; `atom_index` is the atom whose fragment failed.
[[nodiscard]] inline auto target_failure(const CalculationTarget& target,
                                         const methods::MethodFailure& error,
                                         const std::optional<std::size_t> atom_index = std::nullopt)
    -> CalculationFailed {
    auto location = core::IssueLocation{.conformer_index = target.conformer_index};
    if (atom_index.has_value()) {
        location.atom_index = atom_index;
        location.atom_indices = {*atom_index};
    }
    return CalculationFailed{CalculationFailure{.kind = error.kind(),
                                                .message = error.what(),
                                                .molecule_index = target.molecule_index,
                                                .location = std::move(location)}};
}

[[nodiscard]] inline auto
make_calculation_targets(const features::PreparedMoleculeCollection& molecules,
                         const bool requires_conformer) -> std::vector<CalculationTarget> {
    auto targets = std::vector<CalculationTarget>{};
    for (std::size_t molecule_index = 0; molecule_index < molecules.size(); ++molecule_index) {
        const auto& molecule = molecules[molecule_index].molecule();
        const auto target_count = requires_conformer ? molecule.conformer_count() : 1;
        for (std::size_t target_index = 0; target_index < target_count; ++target_index) {
            targets.push_back(CalculationTarget{
                .molecule_index = molecule_index,
                .conformer_index =
                    requires_conformer ? std::optional<std::size_t>{target_index} : std::nullopt});
        }
    }
    return targets;
}

// Calculates every molecule, or every conformer for a method that uses coordinates, and returns the
// charges in input order. `molecules` are the calculated ones, without the fixed ions in
// `fixed_ions`; failures give atoms as in the supplied molecules. Full execution calculates targets
// in parallel; cutoff and cover calculate one target at a time and its fragments in parallel.
// Observers get one computation_started and one computation_finished event, however it ends.
[[nodiscard]] auto calculate_targets(
    const methods::ApplicableMethod& selected,
    const features::PreparedMoleculeCollection& molecules, const FixedIonPartition& fixed_ions = {},
    const ExecutionPolicy& policy = ExecutionPolicy{}, std::size_t max_threads = 0,
    const CalculationObserver& observer = default_calculation_observer()) -> charges::ChargeSet;

} // namespace chargefw::calculation::detail

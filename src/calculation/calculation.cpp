#include <chargefw/calculation/calculation.h>

#include "calculation/assessment_state.h"
#include "calculation/calculation_cancelled.h"
#include "calculation/calculation_request.h"
#include "calculation/charge_checks.h"
#include "calculation/cover_execution.h"
#include "calculation/cutoff_execution.h"
#include "calculation/fixed_ion_partition.h"
#include "calculation/full_execution.h"
#include "calculation/input_checks.h"
#include "calculation/observer_notifications.h"
#include "methods/applicable_method_execution.h"
#include "methods/method_applicability.h"

#include <chargefw/methods/method.h>
#include <chargefw/parameters/models/parameter_set.h>

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::calculation {

namespace {

class ComputationFinishedEmitter {
  public:
    ComputationFinishedEmitter(const CalculationObserver& observer, const ExecutionMode mode,
                               const std::string_view method_id,
                               const std::chrono::steady_clock::time_point started) noexcept
        : observer_{observer}, mode_{mode}, method_id_{method_id}, started_{started} {}

    ComputationFinishedEmitter(const ComputationFinishedEmitter&) = delete;
    auto operator=(const ComputationFinishedEmitter&) -> ComputationFinishedEmitter& = delete;
    ComputationFinishedEmitter(ComputationFinishedEmitter&&) = delete;
    auto operator=(ComputationFinishedEmitter&&) -> ComputationFinishedEmitter& = delete;

    ~ComputationFinishedEmitter() noexcept {
        detail::report_progress(observer_, CalculationProgress{
                                               .phase = CalculationPhase::computation_finished,
                                               .mode = mode_,
                                               .method_id = method_id_,
                                               .elapsed_seconds =
                                                   std::chrono::duration<double>{
                                                       std::chrono::steady_clock::now() - started_}
                                                       .count(),
                                           });
    }

  private:
    const CalculationObserver& observer_;
    ExecutionMode mode_;
    std::string_view method_id_;
    std::chrono::steady_clock::time_point started_;
};

// One record per coordination bond of the input molecules, for a method that supports
// coordination bonds and a parameter set with entries for them.
[[nodiscard]] auto
make_coordination_records(const core::MoleculeCollection& molecules,
                          const features::PreparedMoleculeCollection& calculated_molecules,
                          const methods::ApplicableMethod& selected,
                          const detail::FixedIonPartition& fixed_ions)
    -> std::vector<CoordinationBondRecord> {
    auto records = std::vector<CoordinationBondRecord>{};
    if (!selected.method->requirements().supports_coordination_bonds ||
        selected.parameter_set == nullptr ||
        std::ranges::none_of(selected.parameter_set->bond().entries(), [](const auto& entry) {
            return entry.key.bond.classification ==
                   parameters::BondParameterClassificationKind::coordination;
        })) {
        return records;
    }
    const auto& bond_entries = selected.parameter_set->bond();
    for (std::size_t molecule_index = 0; molecule_index < molecules.size(); ++molecule_index) {
        const auto& molecule = molecules[molecule_index];
        const auto first_record = records.size();
        for (const auto& bond : molecule.coordination_bonds()) {
            records.push_back({.molecule_index = molecule_index,
                               .first_atom_index = bond.first_atom_index(),
                               .second_atom_index = bond.second_atom_index(),
                               .use = CoordinationBondUse::fixed_ion});
        }
        // The calculated molecule has all but the bonds to fixed ions.
        const auto& classification = selected.classifications.at(molecule_index).coordination();
        const auto& calculated = calculated_molecules[molecule_index].molecule();
        for (std::size_t bond = 0; bond < calculated.coordination_bond_count(); ++bond) {
            auto& record =
                records[first_record + fixed_ions.supplied_coordination_bond(molecule_index, bond)];
            record.use = CoordinationBondUse::no_entry;
            if (const auto entry = classification.entry(bond)) {
                record.use = CoordinationBondUse::used;
                record.parameter_entry_index = *entry;
                record.kappa = bond_entries.parameter(*entry, "kappa");
            }
        }
    }
    return records;
}

[[nodiscard]] auto calculate_request(const CalculationRequest& request,
                                     const detail::FixedIonPartition& fixed_ions)
    -> CalculationResult {
    if (request.selected.method == nullptr) {
        throw std::invalid_argument{"calculation request has no selected method"};
    }

    const auto computation_started = std::chrono::steady_clock::now();
    const auto computation_finished =
        ComputationFinishedEmitter{request.observer, request.execution_policy.mode(),
                                   request.selected.method->id(), computation_started};
    detail::report_progress(request.observer, CalculationProgress{
                                                  .phase = CalculationPhase::computation_started,
                                                  .mode = request.execution_policy.mode(),
                                                  .method_id = request.selected.method->id(),
                                              });

    switch (request.execution_policy.mode()) {
    case ExecutionMode::full:
        return CalculationResult{
            .charges = calculate_full_charges(request.selected, request.molecules,
                                              request.max_threads, request.observer, fixed_ions)};
    case ExecutionMode::cutoff:
        return CalculationResult{.charges = calculate_cutoff_charges(
                                     request.selected, request.molecules, request.execution_policy,
                                     request.max_threads, request.observer, fixed_ions)};
    case ExecutionMode::cover:
        return CalculationResult{.charges = calculate_cover_charges(
                                     request.selected, request.molecules, request.execution_policy,
                                     request.max_threads, request.observer, fixed_ions)};
    }

    throw std::invalid_argument{"unknown execution policy"};
}

// Close atoms matter only to a method using coordinates. A cancelled calculation reports only the
// assessment warnings, so that it does not start a search.
auto execution_input_warnings(const detail::AssessmentState& state, const methods::Method& method,
                              const ExecutionStatus status) -> std::vector<InputIssue> {
    if (!method.requirements().coordinates || status == ExecutionStatus::cancelled) {
        return state.input_warnings;
    }
    return detail::add_close_atom_issues(state.input_warnings, state.molecules,
                                         state.prepared_molecules, state.fixed_ions);
}

// The failure with its target, for the text of the exception.
[[nodiscard]] auto describe_failure(const CalculationFailure& failure) -> std::string {
    auto text = "molecule " + std::to_string(failure.molecule_index + 1);
    if (failure.location.conformer_index.has_value()) {
        text += ", conformer " + std::to_string(*failure.location.conformer_index + 1);
    }
    if (failure.location.atom_index.has_value()) {
        text += ", fragment around atom " + std::to_string(*failure.location.atom_index + 1);
    }
    return text + ": " + failure.message;
}

} // namespace

CalculationFailed::CalculationFailed(CalculationFailure failure)
    : std::runtime_error{describe_failure(failure)}, failure_{std::move(failure)} {}

auto CalculationFailed::failure() const noexcept -> const CalculationFailure& {
    return failure_;
}

auto to_string(const ExecutionStatus value) -> std::string_view {
    switch (value) {
    case ExecutionStatus::success:
        return "success";
    case ExecutionStatus::no_executable_plan:
        return "no_executable_plan";
    case ExecutionStatus::numerical_failure:
        return "numerical_failure";
    case ExecutionStatus::cancelled:
        return "cancelled";
    }
    throw std::invalid_argument{"unknown execution status"};
}

auto to_string(const CoordinationBondUse value) -> std::string_view {
    switch (value) {
    case CoordinationBondUse::used:
        return "used";
    case CoordinationBondUse::no_entry:
        return "no_entry";
    case CoordinationBondUse::fixed_ion:
        return "fixed_ion";
    }
    throw std::invalid_argument{"unknown coordination bond use"};
}

auto calculate(const CalculationRequest& request) -> CalculationResult {
    return calculate_request(request, {});
}

auto ExecutionPlan::with_values(const parameters::ParameterSet* candidate) const
    -> std::optional<methods::ApplicableMethod> {
    if (candidate == nullptr) {
        return std::nullopt;
    }
    const auto* assessed = parameter_set();
    if (assessed == nullptr) {
        throw std::invalid_argument{"method '" + std::string{method().id()} +
                                    "' has no parameters to replace"};
    }
    if (!parameters::compatible(*assessed, *candidate)) {
        throw std::invalid_argument{
            "parameter set '" + std::string{candidate->id()} +
            "' does not have the method, keys, and parameter names of parameter set '" +
            std::string{assessed->id()} + "'"};
    }
    if (candidate->id() == assessed->id()) {
        throw std::invalid_argument{"parameter set with changed values must not keep the ID '" +
                                    std::string{assessed->id()} + "'"};
    }
    // The executors, the charge set, and the provenance all read the candidate through this copy.
    auto replaced = *candidate_;
    replaced.parameter_set = candidate;
    return replaced;
}

auto ExecutionPlan::execute(const parameters::ParameterSet* candidate,
                            const std::size_t max_threads,
                            const CalculationObserver& observer) const -> ExecutionResult {
    const auto with_candidate = with_values(candidate);

    const auto& state = *state_;
    const auto& selected = with_candidate.has_value() ? *with_candidate : *candidate_;
    const auto effective = EffectiveCalculation{
        .method_id = std::string{selected.method->id()},
        .parameter_set_id = methods::detail::parameter_set_id_for(selected),
        .method_options = selected.method_options,
        .execution_policy = policy_,
        .warnings = warnings_,
        .fixed_ions = state.fixed_ions.ions(),
        .coordination_bonds = make_coordination_records(state.molecules, state.prepared_molecules,
                                                        selected, state.fixed_ions)};

    const auto computation_started = std::chrono::steady_clock::now();
    auto status = ExecutionStatus::success;
    auto calculated_charges = std::optional<charges::ChargeSet>{};
    auto failure = std::optional<CalculationFailure>{};

    try {
        auto result = calculate_request(CalculationRequest{.molecules = state.prepared_molecules,
                                                           .selected = selected,
                                                           .execution_policy = policy_,
                                                           .max_threads = max_threads,
                                                           .observer = observer},
                                        state.fixed_ions);
        calculated_charges = state.fixed_ions.with_ions(std::move(result.charges));
    } catch (const CalculationCancelled&) {
        status = ExecutionStatus::cancelled;
    } catch (const CalculationFailed& error) {
        status = ExecutionStatus::numerical_failure;
        failure = error.failure();
    }
    // Anything else, such as an error in ChargeFW or std::bad_alloc, is not a failure of the
    // calculation and propagates.

    auto charge_warnings =
        calculated_charges.has_value()
            ? detail::find_charge_issues(state.molecules, *calculated_charges, state.fixed_ions)
            : std::vector<ChargeIssue>{};
    // Searching molecules with fixed ions anew is part of the computation time.
    auto input_warnings = execution_input_warnings(state, *selected.method, status);
    const auto computation_seconds =
        std::chrono::duration<double>{std::chrono::steady_clock::now() - computation_started}
            .count();
    return ExecutionResult{.status = status,
                           .charges = std::move(calculated_charges),
                           .rejections = state.rejections,
                           .effective = effective,
                           .failure = std::move(failure),
                           .metrics = {.applicability_seconds = state.applicability_seconds,
                                       .computation_seconds = computation_seconds},
                           .input_warnings = std::move(input_warnings),
                           .charge_warnings = std::move(charge_warnings)};
}

auto calculate(const ExecutionPlan& plan, const std::size_t max_threads,
               const CalculationObserver& observer) -> ExecutionResult {
    return plan.execute(nullptr, max_threads, observer);
}

auto calculate(const ExecutionPlan& plan, const parameters::ParameterSet& candidate,
               const std::size_t max_threads, const CalculationObserver& observer)
    -> ExecutionResult {
    return plan.execute(&candidate, max_threads, observer);
}

auto calculate(const AssessmentResult& assessment, const std::size_t max_threads,
               const CalculationObserver& observer) -> ExecutionResult {
    const auto* plan = assessment.default_plan();
    if (plan == nullptr) {
        const auto& state = *assessment.state_;
        return ExecutionResult{.status = ExecutionStatus::no_executable_plan,
                               .charges = std::nullopt,
                               .rejections = state.rejections,
                               .effective = std::nullopt,
                               .failure = std::nullopt,
                               .metrics = {.applicability_seconds = state.applicability_seconds},
                               .input_warnings = state.input_warnings,
                               .charge_warnings = {}};
    }
    return calculate(*plan, max_threads, observer);
}

} // namespace chargefw::calculation

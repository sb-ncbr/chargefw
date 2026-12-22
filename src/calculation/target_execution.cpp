#include "calculation/target_execution.h"

#include "calculation/calculation_cancelled.h"
#include "calculation/fragment_calculation.h"
#include "calculation/observer_notifications.h"
#include "calculation/parallel_for.h"
#include "calculation/target_input.h"
#include "methods/applicable_method_execution.h"
#include "methods/method_call.h"

#include <chrono>
#include <cstddef>
#include <exception>
#include <new>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::calculation::detail {
namespace {

[[nodiscard]] auto seconds_since(const std::chrono::steady_clock::time_point start) -> double {
    return std::chrono::duration<double>{std::chrono::steady_clock::now() - start}.count();
}

// Reports the end of a computation however it ends.
class ComputationScope {
  public:
    ComputationScope(const CalculationObserver& observer, const ExecutionMode mode,
                     const std::string_view method_id) noexcept
        : observer_{observer}, mode_{mode}, method_id_{method_id} {
        report_progress(observer_, {.phase = CalculationPhase::computation_started,
                                    .mode = mode_,
                                    .method_id = method_id_});
    }
    ComputationScope(const ComputationScope&) = delete;
    auto operator=(const ComputationScope&) -> ComputationScope& = delete;
    ComputationScope(ComputationScope&&) = delete;
    auto operator=(ComputationScope&&) -> ComputationScope& = delete;
    ~ComputationScope() noexcept {
        report_progress(observer_, {.phase = CalculationPhase::computation_finished,
                                    .mode = mode_,
                                    .method_id = method_id_,
                                    .elapsed_seconds = seconds_since(started)});
    }

    const std::chrono::steady_clock::time_point started = std::chrono::steady_clock::now();

  private:
    const CalculationObserver& observer_;
    ExecutionMode mode_;
    std::string_view method_id_;
};

} // namespace

auto calculate_targets(const methods::ApplicableMethod& selected,
                       const features::PreparedMoleculeCollection& molecules,
                       const FixedIonPartition& fixed_ions, const ExecutionPolicy& policy,
                       const std::size_t max_threads, const CalculationObserver& observer)
    -> charges::ChargeSet {
    methods::detail::validate_selected_candidate(selected, molecules, !fixed_ions.empty());
    methods::detail::validate_coordinate_targets(selected, molecules);
    const auto& method = *selected.method;
    const auto full = policy.mode() == ExecutionMode::full;
    const auto resources = method.requirements().resources;
    if (!full && !(policy.mode() == ExecutionMode::cutoff ? resources.supports_cutoff
                                                          : resources.supports_cover)) {
        throw std::invalid_argument{"method '" + std::string{method.id()} + "' does not support " +
                                    std::string{to_string(policy.mode())} + " execution"};
    }

    const auto computation = ComputationScope{observer, policy.mode(), method.id()};
    const auto targets = make_calculation_targets(molecules, method.requirements().coordinates);
    auto calculated = std::vector<std::optional<charges::ChargeAssignment>>(targets.size());

    parallel_for_indexed(targets.size(), full ? max_threads : 1, [&](const std::size_t index) {
        const auto& target = targets[index];
        const auto& [molecule_index, conformer_index] = target;
        const auto& molecule = molecules[molecule_index];
        const auto progress = ProgressContext{.observer = observer,
                                              .mode = policy.mode(),
                                              .method_id = method.id(),
                                              .target_index = index,
                                              .target_count = targets.size(),
                                              .molecule_index = molecule_index,
                                              .conformer_index = conformer_index,
                                              .computation_start = computation.started};
        check_cancellation(observer);
        emit_target_event(CalculationPhase::target_started, progress);
        check_cancellation(observer);

        try {
            calculated[index] = charges::ChargeAssignment{
                .target = {.molecule_index = molecule_index, .conformer_index = conformer_index},
                .charges = with_target_input(
                    selected, molecule,
                    selected.uses_parameters() ? &selected.classifications[molecule_index]
                                               : nullptr,
                    conformer_index, fixed_ions.point_sources(molecule_index, conformer_index),
                    [&](const methods::CalculationInput& input) {
                        return full ? methods::detail::calculate_charges(method, input)
                                    : calculate_by_fragments(method, input, policy, max_threads,
                                                             progress);
                    })};
        } catch (const CalculationCancelled&) {
            throw;
        } catch (const FragmentFailure& error) {
            throw target_failure(target, error,
                                 fixed_ions.supplied_atom(molecule_index, error.atom_index()));
        } catch (const FragmentError& error) {
            const auto atom = fixed_ions.supplied_atom(molecule_index, error.atom_index());
            const auto in_fragment = std::logic_error{
                std::string{to_string(policy.mode())} + " fragment around source atom " +
                std::to_string(atom + 1) + " failed: " + error.what()};
            throw std::logic_error{
                make_target_failure_message(selected, molecule, target, in_fragment)};
        } catch (const methods::MethodFailure& error) {
            throw target_failure(target, error);
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            // Anything else a calculation throws is an error in ChargeFW.
            throw std::logic_error{make_target_failure_message(selected, molecule, target, error)};
        }

        emit_target_event(CalculationPhase::target_finished, progress);
    });

    auto assignments = std::vector<charges::ChargeAssignment>{};
    assignments.reserve(calculated.size());
    for (auto& assignment : calculated) {
        assignments.push_back(std::move(*assignment));
    }
    return charges::ChargeSet{std::string{method.id()}, std::move(assignments),
                              methods::detail::parameter_set_id_for(selected)};
}

} // namespace chargefw::calculation::detail

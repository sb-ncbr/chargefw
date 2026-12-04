#pragma once

#include <chargefw/calculation/assessment.h>
#include <chargefw/calculation/charge_issues.h>
#include <chargefw/calculation/observer.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/core/issue_location.h>
#include <chargefw/methods/method_failure.h>
#include <chargefw/methods/method_requirements.h>
#include <chargefw/parameters/models/parameter_set.h>

#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace chargefw::calculation {

struct CalculationMetrics {
    double applicability_seconds = 0.0;
    double computation_seconds = 0.0;
};

// What the calculation did with a coordination bond of the input.
enum class CoordinationBondUse : std::uint8_t {
    // A link of the calculation, with the kappa of the parameter entry it matched.
    used,
    // The parameter set has no entry that it matches.
    no_entry,
    // An atom of it is a fixed ion, which keeps its fixed charge.
    fixed_ion,
};

[[nodiscard]] auto to_string(CoordinationBondUse value) -> std::string_view;

struct CoordinationBondRecord {
    std::size_t molecule_index;
    // Atom indices in the input molecule.
    std::size_t first_atom_index;
    std::size_t second_atom_index;
    CoordinationBondUse use;
    // The bond entry it matched and that entry's kappa, when used.
    std::optional<std::size_t> parameter_entry_index = std::nullopt;
    std::optional<double> kappa = std::nullopt;

    [[nodiscard]] auto operator==(const CoordinationBondRecord&) const -> bool = default;
};

// The concrete candidate and execution policy selected by the application-facing facade.
struct EffectiveCalculation {
    std::string method_id;
    std::optional<std::string> parameter_set_id;
    methods::MethodOptions method_options;
    ExecutionPolicy execution_policy;
    std::vector<ExecutionIssue> warnings;
    std::optional<FixedIons> fixed_ions{};
    // Every coordination bond of the input, in molecule and bond order, when the method supports
    // coordination bonds and the parameter set has entries for them; empty otherwise.
    std::vector<CoordinationBondRecord> coordination_bonds{};
};

// Why a calculation gave no charges: the reason a method gave for one of its targets. The message
// gives only the reason and what to do; it names neither the molecule nor the conformer nor the
// fragment.
struct CalculationFailure {
    methods::FailureKind kind;
    std::string message;
    std::size_t molecule_index;
    // The conformer of the target, for methods that use coordinates. With cutoff or cover
    // execution, atom_index and atom_indices give the atom whose fragment failed, numbered as in
    // the input molecule; a failure of the whole target has none.
    core::IssueLocation location;
};

// Thrown by parameterization::normal_equations() for a failure that calculate() reports in its
// result.
class CalculationFailed : public std::runtime_error {
  public:
    explicit CalculationFailed(CalculationFailure failure);

    [[nodiscard]] auto failure() const noexcept -> const CalculationFailure&;

  private:
    CalculationFailure failure_;
};

enum class ExecutionStatus : std::uint8_t {
    success,
    no_executable_plan,
    numerical_failure,
    cancelled,
};

[[nodiscard]] auto to_string(ExecutionStatus value) -> std::string_view;

// Result of the application-facing facade, which performs applicability and automatic selection.
struct ExecutionResult {
    ExecutionStatus status = ExecutionStatus::success;
    std::optional<charges::ChargeSet> charges;
    std::vector<Rejection> rejections;
    std::optional<EffectiveCalculation> effective;
    // Present exactly when status is numerical_failure.
    std::optional<CalculationFailure> failure;
    CalculationMetrics metrics;
    // The input issues of the assessment, in molecule order.
    std::vector<InputIssue> input_warnings;
    // Cautions about the calculated charges, in assignment order; empty without charges.
    std::vector<ChargeIssue> charge_warnings;

    [[nodiscard]] auto calculated() const noexcept -> bool {
        return status == ExecutionStatus::success && charges.has_value();
    }
};

// Executes one concrete plan from an assessment without repeating preparation, classification, or
// applicability checks. The plan remains reusable after calculation and may be executed repeatedly.
[[nodiscard]] auto calculate(const ExecutionPlan& plan, std::size_t max_threads = 0,
                             const CalculationObserver& observer = default_calculation_observer())
    -> ExecutionResult;

// Executes `plan` as the overload above, with the values of `candidate` instead of the values of
// the plan's parameter set. The assessment's classifications are reused, so `candidate` must be
// compatible with plan.parameter_set(): the same method, entry keys, and parameter names, in the
// same order (parameters::compatible()). Throws std::invalid_argument if the plan's method has no
// parameters, if `candidate` is not compatible, or if `candidate` has the ID of the plan's
// parameter set. The result reports the candidate's parameter-set ID.
[[nodiscard]] auto calculate(const ExecutionPlan& plan, const parameters::ParameterSet& candidate,
                             std::size_t max_threads = 0,
                             const CalculationObserver& observer = default_calculation_observer())
    -> ExecutionResult;

// Estimates the peak working memory and total operations of executing one plan from an assessment
// with a thread limit, capped at oneTBB's allowed parallelism. Fragments of cutoff and
// cover execution are sized from a typical biomolecular atom density. Memory covers the method
// workspaces that can run concurrently and the retained output charges; it excludes
// already-prepared inputs and is not process RSS.
[[nodiscard]] auto estimate(const ExecutionPlan& plan, std::size_t max_threads = 0)
    -> methods::ResourceEstimate;

// Executes the default plan of an assessment, as calculate(plan) does; without a plan, returns a
// no_executable_plan result.
[[nodiscard]] auto calculate(const AssessmentResult& assessment, std::size_t max_threads = 0,
                             const CalculationObserver& observer = default_calculation_observer())
    -> ExecutionResult;

} // namespace chargefw::calculation

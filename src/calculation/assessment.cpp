#include <chargefw/calculation/assessment.h>

#include "assessment_state.h"
#include "execution_assessment.h"
#include "fixed_charge_partition.h"
#include "input_checks.h"

#include <chargefw/calculation/request_error.h>

#include "methods/applicable_method_execution.h"
#include "methods/find_applicable_methods.h"
#include "methods/geometry_issue_messages.h"
#include "methods/parameter_issue_messages.h"

#include <chargefw/methods/method.h>
#include <chargefw/methods/method_registry.h>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

namespace chargefw::calculation {

namespace {

[[nodiscard]] auto parameter_priority_of(const methods::ApplicableMethod& candidate) noexcept
    -> unsigned int {
    return candidate.parameter_set == nullptr ? 0U : candidate.parameter_set->priority();
}

[[nodiscard]] auto parameter_id_of(const methods::ApplicableMethod& candidate) noexcept
    -> std::string_view {
    return candidate.parameter_set == nullptr ? std::string_view{} : candidate.parameter_set->id();
}

[[nodiscard]] auto ranks_before(const methods::ApplicableMethod& first,
                                const methods::ApplicableMethod& second) noexcept -> bool {
    const auto first_method_priority = first.method->metadata().priority;
    const auto second_method_priority = second.method->metadata().priority;
    if (first_method_priority != second_method_priority) {
        return first_method_priority > second_method_priority;
    }

    const auto first_parameter_priority = parameter_priority_of(first);
    const auto second_parameter_priority = parameter_priority_of(second);
    if (first_parameter_priority != second_parameter_priority) {
        return first_parameter_priority > second_parameter_priority;
    }

    if (first.method->id() != second.method->id()) {
        return first.method->id() < second.method->id();
    }
    return parameter_id_of(first) < parameter_id_of(second);
}

[[nodiscard]] auto ranked_candidates(const methods::ApplicabilityResult& applicability)
    -> std::vector<const methods::ApplicableMethod*> {
    auto candidates = std::vector<const methods::ApplicableMethod*>{};
    candidates.reserve(applicability.applicable.size());
    for (const auto& candidate : applicability.applicable) {
        candidates.push_back(&candidate);
    }
    std::ranges::sort(candidates, [](const auto* first, const auto* second) {
        return ranks_before(*first, *second);
    });
    return candidates;
}

// The method a request names. Every check that needs it asks here, so that an unknown ID is the
// same error whichever check comes first.
[[nodiscard]] auto requested_method(const std::string& id) -> const methods::Method& {
    const auto* method = methods::method_registry().find(id);
    if (method == nullptr) {
        throw RequestError{RequestErrorKind::unknown_method,
                           "method '" + id + "' is not registered"};
    }
    return *method;
}

[[nodiscard]] auto assessment_methods(const AssessmentRequest& request)
    -> std::vector<const methods::Method*> {
    const auto& registry = methods::method_registry();
    if (request.method_id.has_value()) {
        return {&requested_method(*request.method_id)};
    }

    auto result = std::vector<const methods::Method*>{};
    result.reserve(registry.methods().size());
    for (const auto& method : registry.methods()) {
        if (request.method_scope == MethodScope::all || method->metadata().recommended) {
            result.push_back(method.get());
        }
    }
    return result;
}

auto validate_assessment_method_options(const AssessmentRequest& request) -> void {
    if (request.method_options.values().empty()) {
        return;
    }
    if (!request.method_id.has_value()) {
        throw RequestError{RequestErrorKind::invalid_method_option,
                           "method options require a method"};
    }
    const auto& method = requested_method(*request.method_id);
    // What the method itself declares is checked first and outside the catch: an error there is
    // not the request's.
    static_cast<void>(methods::make_default_options(method.option_schema()));
    for (const auto& [id, value] : request.method_options.values()) {
        try {
            methods::validate_method_option(method.option_schema(), id, value);
        } catch (const std::invalid_argument& error) {
            throw RequestError{RequestErrorKind::invalid_method_option, error.what(), id};
        }
    }
}

auto validate_unique_parameter_set_ids(const AssessmentRequest& request) -> void {
    auto ids = std::unordered_set<std::string_view>{};
    ids.reserve(request.parameter_sets.size());
    for (const auto& parameter_set : request.parameter_sets) {
        const auto id = parameter_set.id();
        if (!ids.insert(id).second) {
            throw std::invalid_argument{"duplicate parameter set id '" + std::string{id} +
                                        "' in assessment request"};
        }
    }
}

auto validate_resource_policy(const ResourcePolicy& resource_policy) -> void {
    if (resource_policy.cover_threshold.has_value() &&
        !resource_policy.cutoff_threshold.has_value()) {
        throw RequestError{RequestErrorKind::invalid_execution,
                           "cover atom threshold requires a finite cutoff atom threshold"};
    }
    if (resource_policy.cover_threshold.has_value() &&
        *resource_policy.cover_threshold < *resource_policy.cutoff_threshold) {
        throw RequestError{RequestErrorKind::invalid_execution,
                           "cover atom threshold must not be smaller than cutoff atom threshold"};
    }
}

auto retain_requested_parameter_set(AssessmentRequest& request) -> void {
    if (!request.parameter_set_id.has_value()) {
        return;
    }
    // In this order in every interface: the method must exist, then the set, and only then is
    // it asked whether the two go together.
    const auto* const method =
        request.method_id.has_value() ? &requested_method(*request.method_id) : nullptr;
    const auto found = std::ranges::find_if(
        request.parameter_sets, [&request](const parameters::ParameterSet& parameter_set) {
            return parameter_set.id() == *request.parameter_set_id;
        });
    if (found == request.parameter_sets.end()) {
        throw RequestError{RequestErrorKind::unknown_parameter_set,
                           "unknown parameter set '" + *request.parameter_set_id + "'"};
    }
    if (method == nullptr) {
        throw RequestError{RequestErrorKind::incompatible_parameter_set,
                           "parameter-set selection requires an explicit method"};
    }
    if (!method->requirements().requires_parameters()) {
        throw RequestError{RequestErrorKind::incompatible_parameter_set,
                           "method '" + *request.method_id + "' does not accept a parameter set"};
    }
    if (!found->method_id().empty() && found->method_id() != *request.method_id) {
        throw RequestError{RequestErrorKind::incompatible_parameter_set,
                           "parameter set '" + *request.parameter_set_id + "' belongs to method '" +
                               std::string{found->method_id()} + "', not '" + *request.method_id +
                               "'"};
    }

    std::erase_if(request.parameter_sets,
                  [&request](const parameters::ParameterSet& parameter_set) {
                      return parameter_set.id() != *request.parameter_set_id;
                  });
}

[[nodiscard]] auto remap_fixed_ion_issue(methods::PrerequisiteIssue issue,
                                         const detail::FixedChargePartition& partition,
                                         const core::MoleculeCollection& original_molecules)
    -> methods::PrerequisiteIssue {
    if (!issue.molecule_index.has_value()) {
        return issue;
    }

    const auto molecule_index = *issue.molecule_index;
    const auto& target = partition.targets.at(molecule_index);
    const auto& original_molecule = original_molecules[molecule_index];

    auto& location = issue.location;
    if (location.atom_index.has_value()) {
        location.atom_index = target.active_atom_indices.at(*location.atom_index);
    }
    if (location.other_atom_index.has_value()) {
        location.other_atom_index = target.active_atom_indices.at(*location.other_atom_index);
    }
    if (location.bond_index.has_value()) {
        location.bond_index = target.active_bond_indices.at(*location.bond_index);
    }
    // Active indices are in the order of the original ones, so the lists stay sorted.
    for (auto& atom_index : location.atom_indices) {
        atom_index = target.active_atom_indices.at(atom_index);
    }
    for (auto& bond_index : location.bond_indices) {
        bond_index = target.active_bond_indices.at(bond_index);
    }

    // Described again in the original molecule, whose atom numbering the user knows.
    if (issue.kind == methods::PrerequisiteIssueKind::parameter_classification_failed) {
        if (!location.atom_indices.empty()) {
            issue.message = methods::detail::missing_atom_parameters_message(original_molecule,
                                                                             location.atom_indices);
        } else if (!location.bond_indices.empty()) {
            issue.message = methods::detail::missing_bond_parameters_message(original_molecule,
                                                                             location.bond_indices);
        }
    } else if (issue.kind == methods::PrerequisiteIssueKind::invalid_geometry) {
        issue.message = methods::detail::invalid_geometry_message(original_molecule, location);
    }
    return issue;
}

} // namespace

auto method_scope_from_string(const std::string_view value) -> MethodScope {
    if (value == "recommended") {
        return MethodScope::recommended;
    }
    if (value == "all") {
        return MethodScope::all;
    }
    throw std::invalid_argument{"unknown method scope: " + std::string{value}};
}

auto to_string(const MethodScope value) -> std::string_view {
    switch (value) {
    case MethodScope::recommended:
        return "recommended";
    case MethodScope::all:
        return "all";
    }
    throw std::invalid_argument{"unknown method scope"};
}

AssessmentResult::AssessmentResult(std::shared_ptr<const detail::AssessmentState> state,
                                   std::vector<ExecutionPlan> plans)
    : state_{std::move(state)}, plans_{std::move(plans)} {}

AssessmentResult::~AssessmentResult() = default;

// The state is shared, not taken, so that the moved-from assessment stays readable, without plans.
AssessmentResult::AssessmentResult(AssessmentResult&& other) noexcept
    // NOLINTNEXTLINE(performance-move-constructor-init): the state is shared, not taken.
    : state_{other.state_}, plans_{std::move(other.plans_)} {}

ExecutionPlan::ExecutionPlan(std::shared_ptr<const detail::AssessmentState> state,
                             const methods::ApplicableMethod& candidate, ExecutionPolicy policy,
                             std::vector<ExecutionIssue> warnings)
    : state_{std::move(state)}, candidate_{&candidate}, policy_{policy},
      warnings_{std::move(warnings)} {}

auto ExecutionPlan::method() const noexcept -> const methods::Method& {
    return *candidate_->method;
}

auto ExecutionPlan::parameter_set() const noexcept -> const parameters::ParameterSet* {
    return candidate_->parameter_set;
}

auto ExecutionPlan::method_options() const noexcept -> const methods::MethodOptions& {
    return candidate_->method_options;
}

auto ExecutionPlan::policy() const noexcept -> const ExecutionPolicy& {
    return policy_;
}

auto ExecutionPlan::warnings() const noexcept -> std::span<const ExecutionIssue> {
    return warnings_;
}

auto ExecutionPlan::classifications() const noexcept
    -> std::span<const parameters::ParameterClassification> {
    return candidate_->classifications;
}

auto AssessmentResult::assess_prepared(
    const std::shared_ptr<detail::AssessmentState>& state,
    const std::span<const methods::Method* const> selected_methods,
    const parameters::ClassificationOptions& classification_options,
    const ResourcePolicy& resource_policy, const methods::MethodOptions& method_options,
    const ExecutionSelection& execution_selection) -> std::vector<ExecutionPlan> {
    auto& rejections = state->rejections;
    auto plans = std::vector<ExecutionPlan>{};
    auto applicable_methods = std::vector<const methods::Method*>{};
    applicable_methods.reserve(selected_methods.size());
    for (const auto* method : selected_methods) {
        if (state->fixed_charge_partition != nullptr &&
            !method->requirements().supports_fixed_point_sources) {
            rejections.push_back(Rejection{
                .method_id = std::string{method->id()},
                .parameter_set_id = std::nullopt,
                .policy = std::nullopt,
                .issues = {methods::PrerequisiteIssue{
                    .kind = methods::PrerequisiteIssueKind::unsupported_fixed_ions,
                    .message = "the method does not support fixed ions"}},
            });
            continue;
        }
        applicable_methods.push_back(method);
    }

    state->applicability =
        methods::find_applicable_methods({.molecules = state->prepared_molecules,
                                          .methods = applicable_methods,
                                          .parameter_sets = state->parameter_sets,
                                          .classification_options = classification_options,
                                          .method_options = method_options});
    rejections.reserve(rejections.size() + state->applicability.rejected.size());
    for (const auto& candidate : state->applicability.rejected) {
        auto issues = std::vector<RejectionIssue>{};
        issues.reserve(candidate.issues.size());
        for (const auto& issue : candidate.issues) {
            issues.emplace_back(
                state->fixed_charge_partition != nullptr
                    ? remap_fixed_ion_issue(issue, *state->fixed_charge_partition, state->molecules)
                    : issue);
        }
        rejections.push_back(Rejection{
            .method_id = std::string{applicable_methods[candidate.method_index]->id()},
            .parameter_set_id =
                candidate.parameter_set_index.has_value()
                    ? std::optional{std::string{
                          state->parameter_sets[*candidate.parameter_set_index].id()}}
                    : std::nullopt,
            .policy = std::nullopt,
            .issues = std::move(issues),
        });
    }
    const auto candidates = ranked_candidates(state->applicability);
    const auto policy_for = [&execution_selection](const ExecutionMode mode) {
        const auto radius = mode == ExecutionMode::full
                                ? std::optional<double>{}
                                : std::optional{execution_selection.radius().value_or(
                                      default_automatic_reduced_radius)};
        return ExecutionPolicy{mode, radius};
    };
    const auto append_rejection = [&rejections,
                                   &policy_for](const methods::ApplicableMethod& candidate,
                                                const ExecutionMode mode,
                                                const detail::ExecutionAssessment& assessment) {
        auto issues = std::vector<RejectionIssue>{};
        issues.reserve(assessment.issues.size());
        for (const auto& issue : assessment.issues) {
            issues.emplace_back(issue);
        }
        rejections.push_back(Rejection{
            .method_id = std::string{candidate.method->id()},
            .parameter_set_id = methods::detail::parameter_set_id_for(candidate),
            .policy = policy_for(mode),
            .issues = std::move(issues),
        });
    };
    const auto consider_mode = [&state, &plans, &resource_policy, &policy_for, &append_rejection](
                                   const methods::ApplicableMethod& candidate,
                                   const ExecutionMode mode, const bool permit_warnings) {
        // Cutoff and cover fragments are built from the bonds alone, so they would leave out the
        // coordination bonds that the parameter set matched.
        if (mode != ExecutionMode::full) {
            for (std::size_t index = 0; index < candidate.classifications.size(); ++index) {
                const auto entries =
                    candidate.classifications[index].coordination().parameter_entry_indices();
                if (std::ranges::any_of(entries,
                                        [](const auto& entry) { return entry.has_value(); })) {
                    append_rejection(
                        candidate, mode,
                        detail::ExecutionAssessment{
                            .availability = detail::ExecutionAvailability::unsupported,
                            .issues = {{.kind = ExecutionIssueKind::unsupported_execution_mode,
                                        .message = "coordination bonds are calculated only in full "
                                                   "execution, not in " +
                                                   std::string{to_string(mode)} + " execution",
                                        .molecule_index = index}}});
                    return;
                }
            }
        }
        auto assessment = detail::assess_execution(*candidate.method, state->prepared_molecules,
                                                   resource_policy, mode);
        if (assessment.availability == detail::ExecutionAvailability::unsupported ||
            (!permit_warnings &&
             assessment.availability == detail::ExecutionAvailability::available_with_warning)) {
            append_rejection(candidate, mode, assessment);
            return;
        }
        plans.push_back(
            ExecutionPlan{state, candidate, policy_for(mode), std::move(assessment.issues)});
    };

    for (const auto* candidate : candidates) {
        switch (execution_selection.mode()) {
        case ExecutionSelectionMode::automatic:
            consider_mode(*candidate, ExecutionMode::full, false);
            consider_mode(*candidate, ExecutionMode::cutoff, false);
            consider_mode(*candidate, ExecutionMode::cover, false);
            break;
        case ExecutionSelectionMode::full:
            consider_mode(*candidate, ExecutionMode::full, true);
            break;
        case ExecutionSelectionMode::cutoff:
            consider_mode(*candidate, ExecutionMode::cutoff, true);
            break;
        case ExecutionSelectionMode::cover:
            consider_mode(*candidate, ExecutionMode::cover, true);
            break;
        }
    }
    return plans;
}

auto AssessmentResult::applicability_seconds() const noexcept -> double {
    return state_->applicability_seconds;
}

auto AssessmentResult::molecules() const noexcept -> const core::MoleculeCollection& {
    return state_->molecules;
}

auto AssessmentResult::plans() const& noexcept -> std::span<const ExecutionPlan> {
    return plans_;
}

auto AssessmentResult::rejections() const noexcept -> std::span<const Rejection> {
    return state_->rejections;
}

auto AssessmentResult::input_warnings() const noexcept -> std::span<const InputIssue> {
    return state_->input_warnings;
}

auto AssessmentResult::default_plan() const& noexcept -> const ExecutionPlan* {
    return plans_.empty() ? nullptr : &plans_.front();
}

auto AssessmentResult::assess_owned(AssessmentRequest request) -> AssessmentResult {
    const auto started = std::chrono::steady_clock::now();
    auto fixed_charge_partition = std::unique_ptr<detail::FixedChargePartition>{};
    if (request.fixed_ions.has_value() && !request.fixed_ions->sources.empty()) {
        fixed_charge_partition = std::make_unique<detail::FixedChargePartition>(
            detail::make_fixed_charge_partition(request.molecules, *request.fixed_ions));
    }
    validate_assessment_method_options(request);
    validate_unique_parameter_set_ids(request);
    validate_resource_policy(request.resource_policy);
    const auto selected_methods = assessment_methods(request);
    const auto classification_options =
        parameters::ClassificationOptions{.parameter_matching = request.parameter_matching};
    const auto execution_selection = request.execution;
    const auto resource_policy = request.resource_policy;
    retain_requested_parameter_set(request);
    auto method_options = std::move(request.method_options);
    const auto state = std::make_shared<detail::AssessmentState>(std::move(request.molecules),
                                                                 std::move(request.parameter_sets),
                                                                 std::move(fixed_charge_partition));
    state->input_warnings = detail::find_input_issues(state->molecules);
    auto plans = assess_prepared(state, selected_methods, classification_options, resource_policy,
                                 method_options, execution_selection);
    state->applicability_seconds =
        std::chrono::duration<double>{std::chrono::steady_clock::now() - started}.count();
    return AssessmentResult{state, std::move(plans)};
}

auto assess(const AssessmentRequest& request) -> AssessmentResult {
    return AssessmentResult::assess_owned(request);
}

auto assess(AssessmentRequest&& request) -> AssessmentResult {
    return AssessmentResult::assess_owned(std::move(request));
}

} // namespace chargefw::calculation

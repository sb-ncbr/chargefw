#include "support/test_exceptions.h"

#include "support/test_calculation.h"
#include "support/test_molecules.h"
#include "support/test_parameters.h"

#include <algorithm>
#include <chargefw/calculation/calculation.h>
#include <chargefw/calculation/request_error.h>
#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/core/position.h>
#include <chargefw/features/prepared_molecule_collection.h>
#include <chargefw/methods/method.h>
#include <chargefw/methods/method_metadata.h>
#include <chargefw/methods/method_options.h>
#include <chargefw/methods/method_registry.h>
#include <chargefw/methods/method_requirements.h>
#include <chargefw/parameterization/parameter_vector.h>
#include <chargefw/parameters/models/atom_parameters.h>
#include <chargefw/parameters/models/common_parameters.h>
#include <chargefw/parameters/models/parameter_set.h>
#include <chargefw/parameters/models/parameter_set_metadata.h>
#include <cmath>
#include <limits>
#include <optional>
#include <snitch/snitch.hpp>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace calculation = chargefw::calculation;

TEST_CASE("unknown method scope values are invalid arguments", "[calculation][assessment]") {
    // Deliberately outside MethodScope, to check that it is rejected.
    // NOLINTNEXTLINE(clang-analyzer-optin.core.EnumCastOutOfRange)
    CHECK_THROWS_AS(calculation::to_string(static_cast<calculation::MethodScope>(255)),
                    std::invalid_argument);
}
namespace charges = chargefw::charges;
namespace core = chargefw::core;
namespace features = chargefw::features;
namespace methods = chargefw::methods;
namespace parameterization = chargefw::parameterization;
namespace parameters = chargefw::parameters;

using chargefw::test::calculate_application;

namespace {

auto make_parameter_set(std::string id, std::string method_id, const std::uint16_t priority)
    -> chargefw::parameters::ParameterSet {
    return chargefw::parameters::ParameterSet{
        chargefw::parameters::ParameterSetMetadata{.id = std::move(id),
                                                   .method_id = std::move(method_id),
                                                   .name = "Test parameters",
                                                   .priority = priority},
        {},
        chargefw::parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  1, chargefw::parameters::AtomParameterClassificationKind::plain, "*"),
              .parameters = {{.name = "value", .value = 1.0}}},
             {.key = chargefw::test::atom_key(
                  8, chargefw::parameters::AtomParameterClassificationKind::plain, "*"),
              .parameters = {{.name = "value", .value = 1.0}}}}}};
}

auto make_singular_eem_parameter_set() -> chargefw::parameters::ParameterSet {
    return chargefw::parameters::ParameterSet{
        chargefw::parameters::ParameterSetMetadata{
            .id = "singular-eem", .method_id = "eem", .name = "Singular EEM parameters"},
        chargefw::parameters::CommonParameters{{{.name = "kappa", .value = 1.0}}},
        chargefw::parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  1, chargefw::parameters::AtomParameterClassificationKind::plain, "*"),
              .parameters = {{.name = "A", .value = 1.0}, {.name = "B", .value = 1.0}}},
             {.key = chargefw::test::atom_key(
                  8, chargefw::parameters::AtomParameterClassificationKind::plain, "*"),
              .parameters = {{.name = "A", .value = 2.0}, {.name = "B", .value = 1.0}}}}}};
}

auto make_singular_eem_molecule() -> core::Molecule {
    return core::Molecule{
        std::vector{core::Atom{1}, core::Atom{8}},
        {},
        {core::Conformer{{core::Position{0.0, 0.0, 0.0}, core::Position{1.0, 0.0, 0.0}}}},
        "singular-eem"};
}

auto make_duplicate_parameter_request(const std::string_view first_method_id,
                                      const std::string_view second_method_id,
                                      const bool explicit_selection)
    -> calculation::AssessmentRequest {
    auto request = calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {make_parameter_set("duplicate", std::string{first_method_id}, 0),
                           make_parameter_set("duplicate", std::string{second_method_id}, 0)}};
    if (explicit_selection) {
        request.method_id = "qeq";
        request.parameter_set_id = "duplicate";
    }
    return request;
}

// An H-O pair 2 apart with narrow widths: the bond interaction is exactly 1/2, so the 1 x 1
// split-charge system 1 + 1 - 2 * 1/2 + kappa is exactly zero for kappa = -1.
auto make_singular_sqe_pair() -> std::pair<core::Molecule, chargefw::parameters::ParameterSet> {
    const auto atom_parameters = std::vector<chargefw::parameters::NamedParameter>{
        {.name = "electronegativity", .value = 1.0},
        {.name = "hardness", .value = 1.0},
        {.name = "width", .value = 0.1}};
    return {core::Molecule{std::vector{core::Atom{1}, core::Atom{8}},
                           std::vector{core::Bond{0, 1, core::BondOrder::SINGLE}},
                           {core::Conformer{{core::Position{.x = 0.0}, core::Position{.x = 2.0}}}},
                           "singular-sqe"},
            chargefw::parameters::ParameterSet{
                chargefw::parameters::ParameterSetMetadata{
                    .id = "test-sqe", .method_id = "sqe", .name = "Singular SQE parameters"},
                {},
                chargefw::parameters::AtomParameters{
                    {{.key = chargefw::test::plain_atom_key(1), .parameters = atom_parameters},
                     {.key = chargefw::test::plain_atom_key(8), .parameters = atom_parameters}}},
                chargefw::parameters::BondParameters{
                    {{.key = chargefw::test::single_bond_key(1, 8),
                      .parameters = {{.name = "kappa", .value = -1.0}}}}}}};
}

auto make_double_bonded_carbons() -> core::Molecule {
    return core::Molecule{std::vector{core::Atom{6}, core::Atom{6}},
                          std::vector{core::Bond{0, 1, core::BondOrder::DOUBLE}},
                          {},
                          "double-bonded-carbons"};
}

auto make_permissive_peoe_parameter_set() -> chargefw::parameters::ParameterSet {
    return chargefw::parameters::ParameterSet{
        chargefw::parameters::ParameterSetMetadata{.id = "permissive-peoe-parameters",
                                                   .method_id = "peoe",
                                                   .name = "Permissive PEOE parameters"},
        chargefw::parameters::CommonParameters{{{.name = "dampH", .value = 1.0}}},
        chargefw::parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  6, chargefw::parameters::AtomParameterClassificationKind::highest_bond_order,
                  "1"),
              .parameters = {{.name = "A", .value = 1.0},
                             {.name = "B", .value = 1.0},
                             {.name = "C", .value = 1.0}}}}}};
}

} // namespace

static_assert(std::is_move_constructible_v<calculation::AssessmentResult>);
static_assert(!std::is_move_assignable_v<calculation::AssessmentResult>);
static_assert(std::is_copy_constructible_v<calculation::ExecutionPlan>);
// Plans are read only from an assessment that outlives the expression.
template <typename Assessment>
concept has_default_plan =
    requires(Assessment assessment) { static_cast<Assessment&&>(assessment).default_plan(); };
static_assert(has_default_plan<const calculation::AssessmentResult&>);
static_assert(!has_default_plan<calculation::AssessmentResult>);
static_assert(
    std::is_same_v<decltype(std::declval<const calculation::AssessmentResult&>().molecules()),
                   const core::MoleculeCollection&>);

TEST_CASE("assessment owns its inputs across lvalue, rvalue, and relocation",
          "[calculation][calculation]") {
    const auto make_request = [] {
        return calculation::AssessmentRequest{
            .molecules = core::MoleculeCollection{std::vector{make_double_bonded_carbons()}},
            .parameter_sets = {make_permissive_peoe_parameter_set()},
            .method_id = "peoe",
            .parameter_set_id = "permissive-peoe-parameters",
            .parameter_matching = parameters::ParameterMatching::permissive};
    };
    // The lvalue overload copies its inputs, so the assessment outlives the request.
    const auto copied = [&] {
        const auto request = make_request();
        return calculation::assess(request);
    }();
    auto consumed = calculation::assess(make_request());
    const auto& owned_molecules = consumed.molecules();
    const auto relocated = std::move(consumed);
    CHECK(&relocated.molecules() == &owned_molecules);
    // The moved-from assessment stays readable and has no plans.
    // NOLINTBEGIN(bugprone-use-after-move): the moved-from source is under test.
    CHECK(consumed.plans().empty());
    CHECK(consumed.rejections().size() == relocated.rejections().size());
    // NOLINTEND(bugprone-use-after-move)

    const auto copied_result = calculation::calculate(copied);
    const auto relocated_result = calculation::calculate(relocated);
    for (const auto* result : {&copied_result, &relocated_result}) {
        REQUIRE(result->calculated());
        REQUIRE(result->effective.has_value());
        CHECK(result->effective->method_id == "peoe");
        CHECK(result->effective->parameter_set_id ==
              std::optional<std::string>{"permissive-peoe-parameters"});
        CHECK(result->charges->assignment(0).charges.size() == 2);
    }
    CHECK(std::ranges::equal(copied_result.charges->assignment(0).charges.values(),
                             relocated_result.charges->assignment(0).charges.values()));

    // A copied plan calculates after its assessment is destroyed.
    const auto plan = [&] {
        const auto assessment = calculation::assess(make_request());
        return *assessment.default_plan();
    }();
    const auto kept_result = calculation::calculate(plan);
    REQUIRE(kept_result.calculated());

    // Moving a plan, by construction or assignment, leaves the source a complete plan.
    auto source = plan;
    // NOLINTBEGIN(bugprone-use-after-move,performance-move-const-arg): moves copy, under test.
    auto moved = std::move(source);
    moved = std::move(source);
    CHECK(calculation::calculate(source).calculated());
    CHECK(calculation::estimate(source, 1).operations ==
          calculation::estimate(moved, 1).operations);
    // NOLINTEND(bugprone-use-after-move,performance-move-const-arg)
    CHECK(std::ranges::equal(kept_result.charges->assignment(0).charges.values(),
                             copied_result.charges->assignment(0).charges.values()));
}

TEST_CASE("calculation facade reports singular solver failures with target context",
          "[calculation][calculation]") {
    const auto result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{make_singular_eem_molecule()}},
        .parameter_sets = {make_singular_eem_parameter_set()},
        .method_id = "eem",
        .parameter_set_id = "singular-eem"});

    CHECK(result.status == calculation::ExecutionStatus::numerical_failure);
    CHECK(!result.charges.has_value());
    REQUIRE(result.effective.has_value());
    CHECK(result.effective->method_id == "eem");
    CHECK(result.effective->parameter_set_id == std::optional<std::string>{"singular-eem"});
    REQUIRE(result.failure.has_value());
    CHECK(result.failure->kind == methods::FailureKind::no_solution);
    CHECK(result.failure->molecule_index == 0);
    CHECK(result.failure->location == core::IssueLocation{.conformer_index = 0});
}

TEST_CASE("fixed-charge EEM retains provenance on numerical failure",
          "[calculation][calculation]") {
    const auto molecule =
        core::Molecule{std::vector{core::Atom{1, 0}, core::Atom{12, 2}, core::Atom{8, 0}},
                       {},
                       {core::Conformer{{{0.0, 0.0, 0.0}, {0.0, 3.0, 0.0}, {1.0, 0.0, 0.0}}}},
                       "singular-fixed-charge-eem"};
    const auto result = calculation::calculate(calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{molecule}},
        .parameter_sets = {make_singular_eem_parameter_set()},
        .method_id = "eem",
        .parameter_set_id = "singular-eem",
        .fixed_ions = calculation::FixedIons{
            .sources = {{.molecule_index = 0, .atom_index = 1, .charge = 0.25}}}}));

    CHECK(result.status == calculation::ExecutionStatus::numerical_failure);
    CHECK_FALSE(result.charges.has_value());
    REQUIRE(result.effective.has_value());
    REQUIRE(result.effective->fixed_ions.has_value());
    const auto& provenance = *result.effective->fixed_ions;
    REQUIRE(provenance.sources.size() == 1);
    CHECK(provenance.sources[0].charge == 0.25);
}

TEST_CASE("SQE fails on split-charge systems that are not positive definite",
          "[calculation][calculation][sqe]") {
    auto [singular_molecule, singular_parameters] = make_singular_sqe_pair();
    struct Case {
        core::Molecule molecule;
        chargefw::parameters::ParameterSet parameter_set;
    };
    const auto cases = std::array{
        // Strongly negative kappa: indefinite, the energy has no minimum.
        Case{.molecule = chargefw::test::make_water(),
             .parameter_set = chargefw::test::make_sqe_ho_parameters("sqe", {.kappa = -50.0})},
        // Exactly singular: the energy has no unique minimum.
        Case{.molecule = std::move(singular_molecule),
             .parameter_set = std::move(singular_parameters)}};

    for (const auto& test_case : cases) {
        CAPTURE(test_case.molecule.name());
        const auto result = calculate_application(calculation::AssessmentRequest{
            .molecules = core::MoleculeCollection{std::vector{test_case.molecule}},
            .parameter_sets = {test_case.parameter_set},
            .method_id = "sqe",
            .parameter_set_id = "test-sqe"});

        CHECK(result.status == calculation::ExecutionStatus::numerical_failure);
        CHECK_FALSE(result.charges.has_value());
        REQUIRE(result.effective.has_value());
        CHECK(result.effective->method_id == "sqe");
        CHECK(result.effective->parameter_set_id == std::optional<std::string>{"test-sqe"});
        REQUIRE(result.failure.has_value());
        CHECK(result.failure->kind == methods::FailureKind::no_solution);
        CHECK(result.failure->molecule_index == 0);
        CHECK(result.failure->location == core::IssueLocation{.conformer_index = 0});
    }
}

TEST_CASE("per-atom parameters are checked also for a single atom", "[calculation][calculation]") {
    // A neutral hydrogen alone, where the parameter enters only the diagonal of the equations.
    const auto hydrogen = core::Molecule{
        std::vector{core::Atom{1}}, {}, {core::Conformer{{core::Position{}}}}, "hydrogen"};
    const auto key = chargefw::test::plain_atom_key(1);
    struct Case {
        std::string_view method_id;
        parameters::CommonParameters common;
        std::vector<parameters::NamedParameter> atom;
    };
    const auto cases =
        std::array{Case{.method_id = "sfkeem",
                        .common = parameters::CommonParameters{{{.name = "sigma", .value = 1.0}}},
                        .atom = {{.name = "A", .value = 1.0}, {.name = "B", .value = -1.0}}},
                   Case{.method_id = "smpqeq",
                        .common = {},
                        .atom = {{.name = "first", .value = 1.0},
                                 {.name = "second", .value = -1.0},
                                 {.name = "third", .value = 1.0},
                                 {.name = "fourth", .value = 0.1}}}};
    for (const auto& test_case : cases) {
        CAPTURE(test_case.method_id);
        const auto result = calculate_application(calculation::AssessmentRequest{
            .molecules = core::MoleculeCollection{std::vector{hydrogen}},
            .parameter_sets = {parameters::ParameterSet{
                parameters::ParameterSetMetadata{.id = "negative",
                                                 .method_id = std::string{test_case.method_id},
                                                 .name = "Negative"},
                test_case.common,
                parameters::AtomParameters{{{.key = key, .parameters = test_case.atom}}}}},
            .method_id = std::string{test_case.method_id},
            .parameter_set_id = "negative"});

        CHECK(result.status == calculation::ExecutionStatus::numerical_failure);
        REQUIRE(result.failure.has_value());
        CHECK(result.failure->kind == methods::FailureKind::invalid_parameter_value);
    }
}

TEST_CASE("method options are validated and recorded in effective provenance",
          "[calculation][calculation]") {
    auto peoe_options = methods::MethodOptions{};
    peoe_options.set("iters", 1);
    const auto configured_peoe_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{make_double_bonded_carbons()}},
        .parameter_sets = {make_permissive_peoe_parameter_set()},
        .method_id = "peoe",
        .parameter_set_id = "permissive-peoe-parameters",
        .method_options = peoe_options,
        .parameter_matching = parameters::ParameterMatching::permissive});
    REQUIRE(configured_peoe_result.calculated());
    REQUIRE(configured_peoe_result.effective.has_value());
    CHECK(configured_peoe_result.effective->method_options.get<int>("iters") == 1);

    auto invalid_peoe_options = methods::MethodOptions{};
    invalid_peoe_options.set("iters", std::string{"one"});
    const auto calculate_with_invalid_peoe_options = [&] -> void {
        static_cast<void>(calculate_application(calculation::AssessmentRequest{
            .molecules = core::MoleculeCollection{std::vector{make_double_bonded_carbons()}},
            .parameter_sets = {make_permissive_peoe_parameter_set()},
            .method_id = "peoe",
            .parameter_set_id = "permissive-peoe-parameters",
            .method_options = invalid_peoe_options,
            .parameter_matching = parameters::ParameterMatching::permissive}));
    };
    CHECK_THROWS_AS(calculate_with_invalid_peoe_options(), std::invalid_argument);
}

TEST_CASE("assessment reports parameter and automatic method rejections",
          "[calculation][calculation]") {
    const auto rejected_parameter_assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{make_double_bonded_carbons()}},
        .parameter_sets = {make_permissive_peoe_parameter_set()},
        .method_id = "peoe",
        .parameter_set_id = "permissive-peoe-parameters"});
    CHECK(rejected_parameter_assessment.plans().empty());
    REQUIRE(rejected_parameter_assessment.rejections().size() == 1);
    CHECK(rejected_parameter_assessment.rejections()[0].method_id == "peoe");
    CHECK(rejected_parameter_assessment.rejections()[0].parameter_set_id ==
          std::optional<std::string>{"permissive-peoe-parameters"});

    auto automatic_rejected_assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_scope = calculation::MethodScope::all});
    const auto automatic_rejected_result = calculation::calculate(automatic_rejected_assessment);
    const auto rejected_smpqeq = std::ranges::find_if(
        automatic_rejected_result.rejections,
        [](const calculation::Rejection& rejection) { return rejection.method_id == "smpqeq"; });
    REQUIRE(rejected_smpqeq != automatic_rejected_result.rejections.end());
    CHECK(!rejected_smpqeq->issues.empty());
}

TEST_CASE("automatic selection considers methods that are not recommended only when asked for all",
          "[calculation][calculation]") {
    const auto plan_method_ids = [](const calculation::AssessmentRequest& request) {
        const auto assessment = calculation::assess(request);
        auto ids = std::vector<std::string_view>{};
        for (const auto& plan : assessment.plans()) {
            ids.push_back(plan.method().id());
        }
        return ids;
    };
    const auto water = core::MoleculeCollection{std::vector{chargefw::test::make_water()}};

    // VEEM needs no parameters and applies to water, but it is not recommended.
    const auto recommended = plan_method_ids({.molecules = water});
    REQUIRE_FALSE(recommended.empty());
    CHECK(std::ranges::find(recommended, "veem") == recommended.end());

    const auto all =
        plan_method_ids({.molecules = water, .method_scope = calculation::MethodScope::all});
    CHECK(std::ranges::find(all, "veem") != all.end());

    // A named method is assessed whether or not it is recommended.
    const auto named = plan_method_ids({.molecules = water, .method_id = "veem"});
    REQUIRE(named.size() == 1);
    CHECK(named[0] == "veem");
}

TEST_CASE("explicit no-plan assessment reports rejected scientific prerequisites",
          "[calculation][calculation]") {
    auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "smpqeq"});

    CHECK(assessment.plans().empty());
    REQUIRE(assessment.rejections().size() == 1);
    CHECK_FALSE(assessment.rejections()[0].policy.has_value());
    CHECK(assessment.rejections()[0].method_id == "smpqeq");
    CHECK_FALSE(assessment.rejections()[0].issues.empty());

    const auto result = calculation::calculate(assessment);
    CHECK(result.status == calculation::ExecutionStatus::no_executable_plan);
    CHECK_FALSE(result.calculated());
}

TEST_CASE("assessment warns about molecules with carbon but no hydrogen",
          "[calculation][calculation]") {
    // Only carbon monoxide lacks hydrogen. The result of a plan and of a failed assessment both
    // carry the warning, because every method assumes explicit hydrogens.
    const auto carbon_monoxide =
        core::Molecule{std::vector{core::Atom{6}, core::Atom{8}},
                       std::vector{core::Bond{0, 1, core::BondOrder::TRIPLE}}};
    for (const auto* method_id : {"formal", "smpqeq"}) {
        CAPTURE(method_id);
        const auto assessment = calculation::assess(
            calculation::AssessmentRequest{.molecules = core::MoleculeCollection{std::vector{
                                               chargefw::test::make_water(), carbon_monoxide}},
                                           .method_id = std::string{method_id}});
        REQUIRE(assessment.input_warnings().size() == 1);
        const auto& issue = assessment.input_warnings()[0];
        CHECK(issue.kind == calculation::InputIssueKind::hydrogens_missing);
        CHECK(issue.molecule_index == 1);
        CHECK_FALSE(issue.location.conformer_index.has_value());

        const auto result = calculation::calculate(assessment);
        REQUIRE(result.input_warnings.size() == 1);
        CHECK(result.input_warnings[0].molecule_index == 1);
    }
}

TEST_CASE("execution warns about close atoms only for methods using coordinates",
          "[calculation][calculation]") {
    // A hydrogen 0.3 Å from the oxygen, below 0.7 times the sum of their radii, 0.68 Å.
    const auto close_water =
        core::Molecule{std::vector{core::Atom{8}, core::Atom{1}, core::Atom{1}},
                       std::vector{core::Bond{0, 1}, core::Bond{0, 2}},
                       {core::Conformer{{{0.0, 0.0, 0.0}, {0.3, 0.0, 0.0}, {-0.24, 0.93, 0.0}}}}};
    const auto carbon_monoxide =
        core::Molecule{std::vector{core::Atom{6}, core::Atom{8}},
                       std::vector{core::Bond{0, 1, core::BondOrder::TRIPLE}},
                       {core::Conformer{{{0.0, 0.0, 0.0}, {1.13, 0.0, 0.0}}}}};
    const auto molecules = core::MoleculeCollection{std::vector{carbon_monoxide, close_water}};
    const auto kinds = [](const std::span<const calculation::InputIssue> issues) {
        auto result = std::vector<calculation::InputIssueKind>{};
        for (const auto& issue : issues) {
            result.push_back(issue.kind);
        }
        return result;
    };

    const auto topological = calculation::assess(
        calculation::AssessmentRequest{.molecules = molecules, .method_id = "formal"});
    CHECK(kinds(calculation::calculate(topological).input_warnings) ==
          std::vector{calculation::InputIssueKind::hydrogens_missing});

    const auto geometric = calculation::assess(
        calculation::AssessmentRequest{.molecules = molecules, .method_id = "eqeq"});
    CHECK(kinds(geometric.input_warnings()) ==
          std::vector{calculation::InputIssueKind::hydrogens_missing});
    const auto result = calculation::calculate(geometric);
    REQUIRE(kinds(result.input_warnings) ==
            std::vector{calculation::InputIssueKind::hydrogens_missing,
                        calculation::InputIssueKind::atoms_too_close});
    const auto& close = result.input_warnings[1];
    CHECK(close.molecule_index == 1);
    CHECK(close.location.conformer_index == 0);
    CHECK(close.location.atom_index == 1);
    CHECK(close.location.other_atom_index == 0);
    CHECK(close.location.atom_indices == std::vector<std::size_t>{0, 1});
}

TEST_CASE("a parameter set with values the method does not use is rejected",
          "[calculation][calculation]") {
    // EEM uses the atom parameters A and B; a set made for a variant with a third term must not
    // give charges without it. The set is wrong for every molecule, so the issue names none.
    const auto atom_parameters = [](const int atomic_number, const double a) {
        return parameters::AtomParameterEntry{
            .key = chargefw::test::atom_key(
                atomic_number, parameters::AtomParameterClassificationKind::plain, "*"),
            .parameters = {{.name = "A", .value = a},
                           {.name = "B", .value = 1.0},
                           {.name = "C", .value = 0.5}}};
    };
    const auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water(),
                                                          chargefw::test::make_water()}},
        .parameter_sets = {parameters::ParameterSet{
            parameters::ParameterSetMetadata{.id = "extra-term", .method_id = "eem"},
            parameters::CommonParameters{{{.name = "kappa", .value = 1.0}}},
            parameters::AtomParameters{{atom_parameters(1, 1.0), atom_parameters(8, 2.0)}}}},
        .method_id = "eem",
        .parameter_set_id = "extra-term"});

    CHECK(assessment.default_plan() == nullptr);
    REQUIRE(assessment.rejections().size() == 1);
    REQUIRE(assessment.rejections()[0].issues.size() == 1);
    const auto& issue = std::get<methods::PrerequisiteIssue>(assessment.rejections()[0].issues[0]);
    CHECK(issue.kind == methods::PrerequisiteIssueKind::unknown_parameters);
    CHECK_FALSE(issue.molecule_index.has_value());
}

TEST_CASE("missing parameters give one issue for the atoms and one for the bonds",
          "[calculation][calculation]") {
    const auto only_issue = [](const calculation::AssessmentResult& assessment) {
        REQUIRE(assessment.rejections().size() == 1);
        REQUIRE(assessment.rejections()[0].issues.size() == 1);
        return std::get<methods::PrerequisiteIssue>(assessment.rejections()[0].issues[0]);
    };

    // The parameters cover only H and O, so both carbons and the nitrogen lack them.
    const auto atoms = core::Molecule{
        std::vector{core::Atom{6}, core::Atom{1}, core::Atom{7}, core::Atom{6}, core::Atom{8}},
        {},
        {core::Conformer{{{0.0, 0.0, 0.0},
                          {2.0, 0.0, 0.0},
                          {4.0, 0.0, 0.0},
                          {6.0, 0.0, 0.0},
                          {8.0, 0.0, 0.0}}}}};
    const auto atom_issue = only_issue(calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{atoms}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(1.0)},
        .method_id = "eem"}));
    CHECK(atom_issue.kind == methods::PrerequisiteIssueKind::parameter_classification_failed);
    CHECK(atom_issue.location.atom_index == 0);
    CHECK(atom_issue.location.atom_indices == std::vector<std::size_t>{0, 2, 3});

    // The parameters have only the H-O bond, so both O-O bonds lack them.
    const auto bonds = core::Molecule{
        std::vector{core::Atom{1}, core::Atom{8}, core::Atom{8}, core::Atom{8}, core::Atom{1}},
        std::vector{core::Bond{0, 1}, core::Bond{1, 2}, core::Bond{2, 3}, core::Bond{3, 4}},
        {core::Conformer{{{0.0, 0.0, 0.0},
                          {1.0, 0.0, 0.0},
                          {2.5, 0.0, 0.0},
                          {4.0, 0.0, 0.0},
                          {5.0, 0.0, 0.0}}}}};
    const auto bond_issue = only_issue(calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{bonds}},
        .parameter_sets = {chargefw::test::make_sqe_ho_parameters("sqe")},
        .method_id = "sqe"}));
    CHECK(bond_issue.location.bond_index == 1);
    CHECK(bond_issue.location.bond_indices == std::vector<std::size_t>{1, 2});
    CHECK(bond_issue.location.atom_indices.empty());
}

TEST_CASE("charges far from their formal charges are reported, except those of fixed ions",
          "[calculation][calculation]") {
    // Dummy charges are zero, so they are as far from each atom as its formal charge.
    const auto charged = core::Molecule{
        std::vector{core::Atom{7, 7}, core::Atom{1, 0}, core::Atom{6, -7}, core::Atom{1, 6}}};
    const auto dummy = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water(), charged}},
        .method_id = "dummy"});
    REQUIRE(dummy.calculated());
    REQUIRE(dummy.charge_warnings.size() == 1);
    const auto& issue = dummy.charge_warnings[0];
    CHECK(issue.kind == calculation::ChargeIssueKind::charge_out_of_range);
    CHECK(issue.molecule_index == 1);
    CHECK_FALSE(issue.location.conformer_index.has_value());
    // Exactly 6 e away is still in range.
    CHECK(issue.location.atom_indices == std::vector<std::size_t>{0, 2});
    CHECK(issue.location.atom_index == 0);

    // A fixed ion keeps its prescribed charge, however far from its formal charge.
    const auto with_ion =
        core::Molecule{std::vector{core::Atom{1, 0}, core::Atom{8, 0}, core::Atom{12, 0}},
                       {},
                       {core::Conformer{{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {10.0, 0.0, 0.0}}}}};
    const auto fixed = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{with_ion}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(1.0)},
        .method_id = "eem",
        .fixed_ions = calculation::FixedIons{
            .sources = {{.molecule_index = 0, .atom_index = 2, .charge = 7.0}}}});
    REQUIRE(fixed.calculated());
    CHECK(fixed.charges->assignments()[0].charges.values()[2] == 7.0);
    CHECK(fixed.charge_warnings.empty());
}

TEST_CASE("close atoms include fixed ions and keep the original atom indices",
          "[calculation][calculation]") {
    const auto calculate = [](const core::Molecule& molecule,
                              std::vector<calculation::FixedAtomCharge> sources) {
        return calculation::calculate(calculation::assess(calculation::AssessmentRequest{
            .molecules = core::MoleculeCollection{std::vector{molecule}},
            .parameter_sets = {make_singular_eem_parameter_set()},
            .method_id = "eem",
            .parameter_set_id = "singular-eem",
            .fixed_ions = calculation::FixedIons{.sources = std::move(sources)}}));
    };

    // The fixed magnesium is 1.0 Å from the oxygen, below 0.7 times the sum of their radii, 1.45 Å.
    const auto close_ion =
        core::Molecule{std::vector{core::Atom{1, 0}, core::Atom{12, 2}, core::Atom{8, 0}},
                       {},
                       {core::Conformer{{{0.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 0.0}}}}};
    const auto close_result =
        calculate(close_ion, {{.molecule_index = 0, .atom_index = 1, .charge = 2.0}});
    REQUIRE(close_result.input_warnings.size() == 1);
    CHECK(close_result.input_warnings[0].kind == calculation::InputIssueKind::atoms_too_close);
    CHECK(close_result.input_warnings[0].location.atom_index == 2);

    // Two fixed ions may share a position; they are a close pair at 0 Å rather than hiding the
    // others.
    const auto coincident_ions = core::Molecule{
        std::vector{core::Atom{1, 0}, core::Atom{12, 2}, core::Atom{8, 0}, core::Atom{12, 2}},
        {},
        {core::Conformer{{{0.0, 0.0, 0.0}, {1.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}}}}};
    const auto coincident_result =
        calculate(coincident_ions, {{.molecule_index = 0, .atom_index = 1, .charge = 2.0},
                                    {.molecule_index = 0, .atom_index = 3, .charge = 2.0}});
    REQUIRE(coincident_result.input_warnings.size() == 1);
    CHECK(coincident_result.input_warnings[0].kind == calculation::InputIssueKind::atoms_too_close);
    CHECK(coincident_result.input_warnings[0].location.atom_index == 3);
    // Both ions are close to the oxygen as well.
    CHECK(coincident_result.input_warnings[0].location.atom_indices ==
          std::vector<std::size_t>{1, 2, 3});
}

TEST_CASE("explicit full execution reports its plan and effective provenance",
          "[calculation][calculation]") {
    const auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "formal",
        .execution = calculation::ExecutionSelection{calculation::ExecutionSelectionMode::full}});
    REQUIRE(assessment.plans().size() == 1);
    REQUIRE(assessment.default_plan() != nullptr);
    CHECK(assessment.default_plan()->method().id() == "formal");
    CHECK(assessment.default_plan()->policy().mode() == calculation::ExecutionMode::full);

    const auto result = calculation::calculate(assessment, 1);
    REQUIRE(result.calculated());
    CHECK(result.charges->method_id() == std::string_view{"formal"});
    CHECK(result.charges->size() == 1);
    REQUIRE(result.effective.has_value());
    CHECK(result.effective->method_id == "formal");
    CHECK_FALSE(result.effective->parameter_set_id.has_value());
    CHECK(result.effective->execution_policy.mode() == calculation::ExecutionMode::full);
    CHECK(result.effective->warnings.empty());
}

TEST_CASE("resource thresholds guide automatic execution and warn on explicit full execution",
          "[calculation][calculation]") {
    const auto automatic_fallback_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {},
        .resource_policy = {.cutoff_threshold = 2}});
    REQUIRE(automatic_fallback_result.calculated());
    CHECK(automatic_fallback_result.charges->method_id() == std::string_view{"eqeq"});
    REQUIRE(automatic_fallback_result.effective.has_value());
    CHECK(automatic_fallback_result.effective->method_id == "eqeq");
    CHECK(automatic_fallback_result.effective->execution_policy.mode() ==
          calculation::ExecutionMode::cutoff);
    CHECK(automatic_fallback_result.effective->warnings.empty());

    const auto automatic_mgc_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {},
        .method_id = "mgc",
        .resource_policy = {.cutoff_threshold = 2}});
    CHECK(automatic_mgc_result.status == calculation::ExecutionStatus::no_executable_plan);
    CHECK_FALSE(automatic_mgc_result.calculated());
    CHECK_FALSE(automatic_mgc_result.effective.has_value());

    const auto explicit_full_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {},
        .method_id = "mgc",
        .execution = calculation::ExecutionSelection{calculation::ExecutionSelectionMode::full},
        .resource_policy = {.cutoff_threshold = 2}});
    REQUIRE(explicit_full_result.calculated());
    CHECK(explicit_full_result.charges->method_id() == std::string_view{"mgc"});
    REQUIRE(explicit_full_result.effective.has_value());
    CHECK(explicit_full_result.effective->execution_policy.mode() ==
          calculation::ExecutionMode::full);
    REQUIRE(explicit_full_result.effective->warnings.size() == 1);
    CHECK(explicit_full_result.effective->warnings[0].kind ==
          calculation::ExecutionIssueKind::resource_threshold_exceeded);

    const auto unlimited_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {},
        .method_id = "mgc",
        .resource_policy = {.cutoff_threshold = std::nullopt, .cover_threshold = std::nullopt}});
    REQUIRE(unlimited_result.calculated());
    CHECK(unlimited_result.charges->method_id() == std::string_view{"mgc"});
    REQUIRE(unlimited_result.effective.has_value());
    CHECK(unlimited_result.effective->warnings.empty());

    const auto unsupported_cutoff_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {},
        .method_id = "mgc",
        .execution =
            calculation::ExecutionSelection{calculation::ExecutionSelectionMode::cutoff, 8.0}});
    CHECK(unsupported_cutoff_result.status == calculation::ExecutionStatus::no_executable_plan);
    CHECK_FALSE(unsupported_cutoff_result.calculated());
}

TEST_CASE("plan estimates compose unit costs by execution mode", "[calculation][calculation]") {
    // Four waters 20 A apart: every cutoff fragment and cover pivot holds exactly one water.
    auto atoms = std::vector<core::Atom>{};
    auto bonds = std::vector<core::Bond>{};
    auto positions = std::vector<core::Position>{};
    const auto water = chargefw::test::make_water();
    for (std::size_t copy = 0; copy < 4; ++copy) {
        const auto offset = atoms.size();
        for (std::size_t atom_index = 0; atom_index < water.atom_count(); ++atom_index) {
            atoms.push_back(water.atom(atom_index));
            auto position = water.conformer(0).positions()[atom_index];
            position.x += 20.0 * static_cast<double>(copy);
            positions.push_back(position);
        }
        for (const auto& bond : water.bonds()) {
            bonds.emplace_back(offset + bond.first_atom_index(), offset + bond.second_atom_index());
        }
    }
    const auto cluster = core::Molecule{
        std::move(atoms), std::move(bonds), {core::Conformer{std::move(positions)}}, "waters"};
    const auto molecules = core::MoleculeCollection{std::vector{water, cluster}};
    const auto* eqeq = methods::method_registry().find("eqeq");
    REQUIRE(eqeq != nullptr);
    const auto options = methods::make_default_options(eqeq->option_schema());
    const auto water_cost = eqeq->estimate({.atoms = 3, .bonds = 2}, options);
    const auto cluster_cost = eqeq->estimate({.atoms = 12, .bonds = 8}, options);

    const auto full = calculation::assess(
        calculation::AssessmentRequest{.molecules = molecules, .method_id = "eqeq"});
    REQUIRE(full.default_plan() != nullptr);
    REQUIRE(full.default_plan()->policy().mode() == calculation::ExecutionMode::full);
    const auto serial = calculation::estimate(*full.default_plan(), 1);
    const auto parallel = calculation::estimate(*full.default_plan(), 2);
    const auto oversubscribed = calculation::estimate(*full.default_plan(), 8);
    CHECK(std::abs(serial.operations - (water_cost.operations + cluster_cost.operations)) <
          1e-9 * serial.operations);
    // A second thread adds the smaller target's workspace; further threads have no targets to run.
    CHECK(std::abs(parallel.memory_bytes - serial.memory_bytes - water_cost.memory_bytes) <
          1e-9 * parallel.memory_bytes);
    CHECK(oversubscribed.memory_bytes == parallel.memory_bytes);
    CHECK(calculation::estimate(*full.default_plan()).memory_bytes >= serial.memory_bytes);
    // A limit above oneTBB's allowed parallelism runs and estimates at that parallelism.
    const auto unlimited = std::numeric_limits<std::size_t>::max();
    CHECK(calculation::estimate(*full.default_plan(), unlimited).memory_bytes ==
          calculation::estimate(*full.default_plan()).memory_bytes);
    CHECK(calculation::calculate(*full.default_plan(), unlimited).calculated());

    const auto reduced = [&](const calculation::ExecutionSelectionMode kind) {
        return calculation::assess(calculation::AssessmentRequest{
            .molecules = molecules,
            .method_id = "eqeq",
            .execution =
                calculation::ExecutionSelection{kind, calculation::minimum_reduced_radius}});
    };
    const auto cutoff = reduced(calculation::ExecutionSelectionMode::cutoff);
    const auto cover = reduced(calculation::ExecutionSelectionMode::cover);
    REQUIRE(cutoff.default_plan() != nullptr);
    REQUIRE(cover.default_plan() != nullptr);
    const auto cutoff_serial = calculation::estimate(*cutoff.default_plan(), 1);
    const auto cutoff_parallel = calculation::estimate(*cutoff.default_plan(), 4);
    const auto cover_serial = calculation::estimate(*cover.default_plan(), 1);
    // Cutoff runs one fragment per atom in parallel; cover runs fewer fragments.
    CHECK(cutoff_parallel.memory_bytes > cutoff_serial.memory_bytes);
    CHECK(cover_serial.operations < cutoff_serial.operations);
}

TEST_CASE("assessment rejects invalid requests", "[calculation][calculation]") {
    const auto water = core::MoleculeCollection{std::vector{chargefw::test::make_water()}};
    const auto invalid_requests = std::vector<calculation::AssessmentRequest>{
        {.molecules = water, .method_id = "missing"},
        // Options belong to a named method.
        {.molecules = water, .method_options = methods::MethodOptions{{{"iters", 2}}}},
        {.molecules = water, .method_id = "formal", .parameter_set_id = "missing"},
        {.molecules = water,
         .parameter_sets = {make_singular_eem_parameter_set()},
         .parameter_set_id = "singular-eem"},
        {.molecules = water,
         .parameter_sets = {make_singular_eem_parameter_set()},
         .method_id = "formal",
         .parameter_set_id = "singular-eem"},
        {.molecules = water,
         .parameter_sets = {make_singular_eem_parameter_set()},
         .method_id = "qeq",
         .parameter_set_id = "singular-eem"},
        {.molecules = water,
         .resource_policy = {.cutoff_threshold = std::nullopt, .cover_threshold = 10}},
        {.molecules = water, .resource_policy = {.cutoff_threshold = 20, .cover_threshold = 10}}};
    for (const auto& request : invalid_requests) {
        CAPTURE(request.method_id.value_or("automatic"), request.parameter_set_id.value_or(""));
        CHECK_THROWS_AS(static_cast<void>(calculation::assess(request)), std::invalid_argument);
    }

    // A parameter set that is not known, and one that does not go with the method.
    using Kind = calculation::RequestErrorKind;
    const auto sets = std::vector{make_singular_eem_parameter_set()};
    for (const auto& [request, kind] :
         {std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .parameter_sets = sets,
                                                   .method_id = "eem",
                                                   .parameter_set_id = "missing"},
                    Kind::unknown_parameter_set},
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .parameter_sets = sets,
                                                   .method_id = "qeq",
                                                   .parameter_set_id = "singular-eem"},
                    Kind::incompatible_parameter_set},
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .parameter_sets = sets,
                                                   .method_id = "formal",
                                                   .parameter_set_id = "singular-eem"},
                    Kind::incompatible_parameter_set},
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .parameter_sets = sets,
                                                   .parameter_set_id = "singular-eem"},
                    Kind::incompatible_parameter_set},
          // Whether the set exists is asked before whether it goes with the method.
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .parameter_sets = sets,
                                                   .method_id = "formal",
                                                   .parameter_set_id = "missing"},
                    Kind::unknown_parameter_set},
          std::pair{calculation::AssessmentRequest{
                        .molecules = water, .parameter_sets = sets, .parameter_set_id = "missing"},
                    Kind::unknown_parameter_set}}) {
        CAPTURE(request.method_id.value_or("none"), *request.parameter_set_id);
        const auto error = chargefw::test::thrown<calculation::RequestError>(
            [&] { static_cast<void>(calculation::assess(request)); });
        REQUIRE(error.has_value());
        CHECK(error->kind() == kind);
    }

    // A method option names the option, unless the error concerns no single one.
    for (const auto& [request, option] :
         {std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .method_id = "peoe",
                                                   .method_options =
                                                       methods::MethodOptions{{{"iters", 99}}}},
                    std::optional<std::string>{"iters"}},
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .method_id = "peoe",
                                                   .method_options =
                                                       methods::MethodOptions{{{"missing", 1}}}},
                    std::optional<std::string>{"missing"}},
          std::pair{calculation::AssessmentRequest{.molecules = water,
                                                   .method_options =
                                                       methods::MethodOptions{{{"iters", 2}}}},
                    std::optional<std::string>{}}}) {
        const auto error = chargefw::test::thrown<calculation::RequestError>(
            [&] { static_cast<void>(calculation::assess(request)); });
        REQUIRE(error.has_value());
        CHECK(error->kind() == Kind::invalid_method_option);
        CHECK(error->option() == option);
    }

    // The error says which part of the request to change, and is still a std::invalid_argument.
    // An unknown method is the same error whichever check meets it first, here also the check of
    // its options.
    for (const auto& request :
         {calculation::AssessmentRequest{.molecules = water, .method_id = "missing"},
          calculation::AssessmentRequest{.molecules = water,
                                         .method_id = "missing",
                                         .method_options = methods::MethodOptions{{{"iters", 2}}}},
          calculation::AssessmentRequest{
              .molecules = water, .method_id = "missing", .parameter_set_id = "any"}}) {
        try {
            static_cast<void>(calculation::assess(request));
            FAIL_CHECK("an unknown method was accepted");
        } catch (const std::invalid_argument& error) {
            const auto* const request_error =
                dynamic_cast<const calculation::RequestError*>(&error);
            REQUIRE(request_error != nullptr);
            CHECK(request_error->kind() == calculation::RequestErrorKind::unknown_method);
            CHECK(request_error->reason() == "method 'missing' is not registered");
            CHECK_FALSE(request_error->option().has_value());
        }
    }
}

TEST_CASE("assessments expose reusable target-bound execution plans",
          "[calculation][calculation]") {
    auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "eqeq"});

    REQUIRE_FALSE(assessment.plans().empty());
    REQUIRE(assessment.default_plan() == &assessment.plans().front());
    CHECK(assessment.plans().front().method().id() == "eqeq");
    CHECK(assessment.plans().front().policy().mode() == calculation::ExecutionMode::full);
    CHECK(assessment.plans().size() >= 2);

    const auto first = calculation::calculate(assessment.plans().front(), 1);
    const auto repeated = calculation::calculate(assessment.plans().front(), 1);
    REQUIRE(first.calculated());
    REQUIRE(repeated.calculated());
    CHECK(std::ranges::equal(first.charges->assignment(0).charges.values(),
                             repeated.charges->assignment(0).charges.values()));

    const auto cutoff_only = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "eqeq",
        .execution = calculation::ExecutionSelection{calculation::ExecutionSelectionMode::cutoff,
                                                     calculation::minimum_reduced_radius}});
    REQUIRE_FALSE(cutoff_only.plans().empty());
    CHECK(std::ranges::all_of(cutoff_only.plans(), [](const calculation::ExecutionPlan& plan) {
        return plan.policy().mode() == calculation::ExecutionMode::cutoff;
    }));

    const auto resource_limited = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "eqeq",
        .resource_policy = {.cutoff_threshold = 2}});
    REQUIRE_FALSE(resource_limited.plans().empty());
    CHECK(resource_limited.default_plan()->policy().mode() == calculation::ExecutionMode::cutoff);
    CHECK(
        std::ranges::none_of(resource_limited.plans(), [](const calculation::ExecutionPlan& plan) {
            return plan.policy().mode() == calculation::ExecutionMode::full;
        }));
    CHECK(std::ranges::any_of(
        resource_limited.rejections(), [](const calculation::Rejection& rejection) {
            return rejection.policy.has_value() &&
                   rejection.policy->mode() == calculation::ExecutionMode::full;
        }));
}

TEST_CASE("calculation preserves empty-input cardinality", "[calculation][calculation]") {

    // Empty collections and empty targets retain their distinct cardinalities: no collection
    // entries produce no assignments, while an empty molecule still produces one source assignment.
    const auto empty_collection_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector<core::Molecule>{}},
        .method_id = "formal"});
    REQUIRE(empty_collection_result.calculated());
    CHECK(empty_collection_result.charges->empty());

    const auto empty_target_result = calculate_application(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{core::Molecule{{}, {}, {}, "empty"}}},
        .method_id = "formal"});
    REQUIRE(empty_target_result.calculated());
    REQUIRE(empty_target_result.charges->size() == 1);
    CHECK(empty_target_result.charges->assignment(0).charges.empty());
}

TEST_CASE("both assessment overloads reject duplicate parameter-set IDs",
          "[calculation][calculation]") {
    // AssessmentRequest rejects duplicate parameter-set IDs before filtering or applicability. This
    // remains true when the duplicates target the same or different methods and for both overloads.
    for (const auto explicit_selection : {false, true}) {
        for (const auto& [first_method_id, second_method_id] :
             {std::pair{"qeq", "qeq"}, std::pair{"qeq", "eem"}}) {
            const auto lvalue_request = make_duplicate_parameter_request(
                first_method_id, second_method_id, explicit_selection);
            const auto assess_duplicate_lvalue_request = [&lvalue_request] -> void {
                static_cast<void>(calculation::assess(lvalue_request));
            };
            CHECK_THROWS_AS(assess_duplicate_lvalue_request(), std::invalid_argument);

            auto rvalue_request = make_duplicate_parameter_request(
                first_method_id, second_method_id, explicit_selection);
            const auto assess_duplicate_rvalue_request = [&rvalue_request] -> void {
                static_cast<void>(calculation::assess(std::move(rvalue_request)));
            };
            CHECK_THROWS_AS(assess_duplicate_rvalue_request(), std::invalid_argument);
        }
    }
}

TEST_CASE("a plan calculates with candidate parameter values without new assessment",
          "[calculation][calculation]") {
    const auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(1.0)},
        .method_id = "eem",
        .parameter_set_id = "test-eem-ho"});
    const auto* plan = assessment.default_plan();
    REQUIRE(plan != nullptr);
    const auto& assessed = *plan->parameter_set();
    const auto original = calculation::calculate(*plan);
    REQUIRE(original.calculated());

    // The same values under a new ID give the same charges, reported under the new ID.
    const auto copy = parameterization::with_parameter_values(
        assessed, parameterization::parameter_values(assessed), {.id = "copy"});
    const auto same = calculation::calculate(*plan, copy);
    REQUIRE(same.calculated());
    CHECK(std::ranges::equal(same.charges->assignment(0).charges.values(),
                             original.charges->assignment(0).charges.values()));
    CHECK(same.charges->parameter_set_id() == std::optional<std::string_view>{"copy"});
    REQUIRE(same.effective.has_value());
    CHECK(same.effective->parameter_set_id == std::optional<std::string>{"copy"});

    // Equal electronegativities (A) for hydrogen and oxygen give zero charges.
    auto values = parameterization::parameter_values(assessed); // kappa, H: A, B, O: A, B
    values[3] = values[1];
    const auto equal = calculation::calculate(
        *plan, parameterization::with_parameter_values(assessed, values, {.id = "equal"}));
    REQUIRE(equal.calculated());
    for (const auto charge : equal.charges->assignment(0).charges.values()) {
        CHECK(std::abs(charge) < 1e-12);
    }

    // The plan is unchanged and keeps its own values.
    const auto again = calculation::calculate(*plan);
    CHECK(std::ranges::equal(again.charges->assignment(0).charges.values(),
                             original.charges->assignment(0).charges.values()));
}

TEST_CASE("candidate parameter values are rejected for plans and sets they do not fit",
          "[calculation][calculation]") {
    const auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(1.0)},
        .method_id = "eem",
        .parameter_set_id = "test-eem-ho"});
    const auto* plan = assessment.default_plan();
    REQUIRE(plan != nullptr);
    const auto& assessed = *plan->parameter_set();
    const auto values = parameterization::parameter_values(assessed);

    // The assessed set's own ID would report changed values under a published name.
    CHECK_THROWS_AS(calculation::calculate(*plan, parameterization::with_parameter_values(
                                                      assessed, values, assessed.metadata())),
                    std::invalid_argument);
    // Another entry order would read wrong entries through the stored classifications.
    const auto reordered = parameters::ParameterSet{
        {.id = "reordered", .method_id = "eem"},
        assessed.common(),
        parameters::AtomParameters{{assessed.atom()[1], assessed.atom()[0]}}};
    CHECK_THROWS_AS(calculation::calculate(*plan, reordered), std::invalid_argument);

    const auto formal_assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "formal"});
    REQUIRE(formal_assessment.default_plan() != nullptr);
    CHECK_THROWS_AS(calculation::calculate(*formal_assessment.default_plan(),
                                           parameterization::with_parameter_values(
                                               assessed, values, {.id = "candidate"})),
                    std::invalid_argument);
}

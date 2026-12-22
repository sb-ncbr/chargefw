#include "support/test_exceptions.h"
#include "support/test_methods.h"

#include "calculation/parallel_for.h"
#include "calculation/target_execution.h"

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
#include <chargefw/methods/method_requirements.h>

#include <array>
#include <atomic>
#include <cstddef>
#include <exception>
#include <limits>
#include <optional>
#include <snitch/snitch.hpp>
#include <span>
#include <stdexcept>
#include <vector>

#include <oneapi/tbb/task_arena.h>

namespace calculation = chargefw::calculation;
namespace charges = chargefw::charges;
namespace core = chargefw::core;
namespace features = chargefw::features;
namespace methods = chargefw::methods;

namespace {

// Records the threads available to the calls for each conformer, which has its atom at x = 0 or 1,
// and fails for the conformer at `failing_x`.
class ProbeMethod final : public chargefw::test::StubMethod {
  public:
    ProbeMethod()
        : StubMethod{"probe",
                     {.coordinates = true,
                      .resources = {.supports_cutoff = true,
                                    .supports_cover = true,
                                    .reduced_charge_policy =
                                        methods::ReducedChargePolicy::uniform_target_global}}} {}

    [[nodiscard]] auto calculate(const methods::CalculationInput& input) const
        -> charges::AtomicCharges override {
        const auto x = input.geometry().position(0).x;
        concurrency.at(static_cast<std::size_t>(x)) =
            oneapi::tbb::this_task_arena::max_concurrency();
        if (failure != nullptr && x == failing_x) {
            std::rethrow_exception(failure);
        }
        return StubMethod::calculate(input);
    }

    std::exception_ptr failure;
    double failing_x = 0.0;
    mutable std::array<std::atomic<int>, 2> concurrency{};
};

auto make_conformer_pair() -> core::MoleculeCollection {
    return core::MoleculeCollection{std::vector{core::Molecule{
        std::vector{core::Atom{6}},
        {},
        {core::Conformer{{core::Position{}}}, core::Conformer{{core::Position{.x = 1.0}}}},
        "pair"}}};
}

} // namespace

TEST_CASE("every execution mode calculates every target within the thread limit",
          "[calculation][calculation-targets]") {
    const auto molecules = make_conformer_pair();
    const features::PreparedMoleculeCollection prepared{molecules};
    const ProbeMethod method;
    const methods::ApplicableMethod selected{.method = &method, .parameter_set = nullptr};
    for (const auto threads : {std::size_t{0}, std::size_t{1}, std::size_t{2}}) {
        for (const auto& policy :
             {calculation::ExecutionPolicy{},
              calculation::ExecutionPolicy{calculation::ExecutionMode::cutoff, 8.0},
              calculation::ExecutionPolicy{calculation::ExecutionMode::cover, 8.0}}) {
            CAPTURE(threads, calculation::to_string(policy.mode()));
            const auto result =
                calculation::detail::calculate_targets(selected, prepared, {}, policy, threads);
            CHECK(result.size() == 2);
            const auto expected = static_cast<int>(calculation::detail::thread_count(threads));
            CHECK(method.concurrency[0] == expected);
            CHECK(method.concurrency[1] == expected);
        }
    }
}

TEST_CASE("the default thread count stays within the allowed parallelism",
          "[calculation][calculation-targets]") {
    const auto allowed = calculation::detail::thread_count(std::numeric_limits<std::size_t>::max());
    const auto by_default = calculation::detail::thread_count(0);

    CHECK(by_default >= 1);
    CHECK(by_default <= allowed);
    CHECK(calculation::detail::thread_count(1) == 1);
}

TEST_CASE("an indexed loop runs its callable within the thread limit",
          "[calculation][calculation-targets]") {
    for (const auto requested_threads : {std::size_t{1}, std::size_t{2}}) {
        auto concurrency = std::vector<int>(3);
        calculation::detail::parallel_for_indexed(
            concurrency.size(), requested_threads, [&](const std::size_t index) {
                concurrency[index] = oneapi::tbb::this_task_arena::max_concurrency();
            });

        const auto expected =
            static_cast<int>(calculation::detail::thread_count(requested_threads));
        CHECK(concurrency == std::vector<int>(3, expected));
    }
}

TEST_CASE("calculation targets report method failures with their conformer",
          "[calculation][calculation-targets]") {
    const auto molecules = make_conformer_pair();
    const features::PreparedMoleculeCollection prepared{molecules};
    // Fails on the second conformer only, with the given exception.
    auto method = ProbeMethod{};
    method.failing_x = 1.0;
    const methods::ApplicableMethod selected{.method = &method, .parameter_set = nullptr};
    const auto calculate = [&](const std::exception_ptr& error) {
        method.failure = error;
        static_cast<void>(calculation::detail::calculate_targets(selected, prepared));
    };

    const auto failed = chargefw::test::thrown<calculation::CalculationFailed>([&] {
        calculate(std::make_exception_ptr(
            methods::MethodFailure{methods::FailureKind::not_converged, "did not converge"}));
    });
    REQUIRE(failed.has_value());
    const auto* failure = &failed->failure();
    CHECK(failure->kind == methods::FailureKind::not_converged);
    CHECK(failure->message == "did not converge");
    CHECK(failure->molecule_index == 0);
    CHECK(failure->location == core::IssueLocation{.conformer_index = 1});

    // Anything else is an error in ChargeFW, described with its target. An invalid_argument is
    // itself a logic_error, so only the target shows that it was translated.
    CHECK_THROWS_AS(calculate(std::make_exception_ptr(std::runtime_error{"unexpected"})),
                    std::logic_error);
    CHECK_THROWS_MATCHES(calculate(std::make_exception_ptr(std::invalid_argument{"unexpected"})),
                         std::logic_error, snitch::matchers::with_what_contains{"conformer 2"});
}

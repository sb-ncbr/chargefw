#include "methods/builtin/sqeqp.h"

#include "methods/builtin/sqe.h"
#include "methods/builtin/sqe_system.h"
#include "methods/coordination_links.h"
#include "methods/reference_charges.h"

#include <chargefw/core/molecule.h>
#include <chargefw/parameters/models/parameter_view.h>

#include <utility>
#include <vector>

namespace chargefw::methods::builtin {

auto sqe_core::parameterized_initial_charges(const CalculationInput& input)
    -> ParameterizedInitialCharges {
    const auto& molecule = input.molecule();
    const auto atom_count = molecule.atom_count();

    if (atom_count == 0) {
        return {};
    }

    if (const auto references = input.reference_charges(); !references.empty()) {
        return {.values = {references.begin(), references.end()}, .from_q0 = false};
    }

    auto initial_charges = input.parameters().atom("q0");
    // Charge moves along the matched coordination bonds too, so they join bonded parts.
    const auto coordination =
        methods::detail::matched_coordination_bonds(molecule, input.parameters().classification());
    return {.values = methods::detail::component_normalized_charges(
                molecule, input.topology(), std::move(initial_charges), input.target_charge(),
                coordination),
            .from_q0 = true};
}

auto SQEqpMethod::calculate(const CalculationInput& input) const -> charges::AtomicCharges {
    return sqe_core::solve(input, sqe_core::parameterized_initial_charges(input).values).charges;
}

auto SQEqpMethod::reference_charges(const CalculationInput& input) const
    -> std::optional<std::vector<double>> {
    return sqe_core::parameterized_initial_charges(input).values;
}

auto SQEqpMethod::estimate(const TargetSize& target, const MethodOptions& /*options*/) const
    -> ResourceEstimate {
    return sqe_core::estimate(target, true);
}

} // namespace chargefw::methods::builtin

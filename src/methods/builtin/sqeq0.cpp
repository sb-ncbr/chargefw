#include "methods/builtin/sqeq0.h"

#include "methods/builtin/initial_charges.h"
#include "methods/builtin/sqe.h"
#include "methods/builtin/sqe_system.h"

namespace chargefw::methods::builtin {

auto SQEq0Method::calculate(const CalculationInput& input) const -> charges::AtomicCharges {
    return sqe_core::solve(input, detail::formal_initial_charges(input.molecule())).charges;
}

auto SQEq0Method::reference_charges(const CalculationInput& input) const
    -> std::optional<std::vector<double>> {
    return detail::formal_initial_charges(input.molecule());
}

auto SQEq0Method::estimate(const TargetSize& target, const MethodOptions& /*options*/) const
    -> ResourceEstimate {
    return sqe_core::estimate(target, true);
}

} // namespace chargefw::methods::builtin

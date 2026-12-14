#pragma once

#include <chargefw/charges/atomic_charges.h>
#include <chargefw/methods/calculation_input.h>

#include <Eigen/Core>

#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace chargefw::methods::builtin::sqe_core {

// The SQE equations of one input with at least one link, as solve() leaves them. The exact
// derivatives (src/parameterization) reuse them, so that both use the same system.
struct System {
    // J: hardness on the diagonal, the atom-atom interactions off it.
    Eigen::MatrixXd charge_matrix;
    // Empty without initial charges.
    Eigen::VectorXd initial_charges;
    // The atoms (i, j) of each link: the bonds, then the coordination bonds the parameter set has
    // entries for (methods/coordination_links.h).
    std::vector<std::pair<Eigen::Index, Eigen::Index>> bonds;
    // S = T J T^T + diag(kappa); its lower triangle holds the Cholesky factor.
    Eigen::MatrixXd split_matrix;
    // T r.
    Eigen::VectorXd split_rhs;
    // p.
    Eigen::VectorXd split_charges;
};

// The charges of one input and the system that gave them. Without a link, the charges are zero or
// the initial charges, and there is no system.
struct Solution {
    charges::AtomicCharges charges;
    std::optional<System> system;
};

// The charges of every SQE-family method, with its initial charges, if any. Throws MethodFailure
// when S is not positive definite and charges::NonFiniteCharges for charges that are not finite.
[[nodiscard]] auto solve(const CalculationInput& input,
                         std::span<const double> initial_charge_values = {}) -> Solution;

// The initial charges of SQE+qp (sqeqp.cpp), as its calculate() uses them.
struct ParameterizedInitialCharges {
    // None without atoms; the reference charges when the input has them; otherwise the atom
    // parameter q0, normalized per bonded part.
    std::vector<double> values;
    // Whether `values` come from q0, rather than from reference charges or no atoms.
    bool from_q0 = false;
};
[[nodiscard]] auto parameterized_initial_charges(const CalculationInput& input)
    -> ParameterizedInitialCharges;

} // namespace chargefw::methods::builtin::sqe_core

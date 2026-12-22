#include "methods/builtin/sqeqp.h"

#include "features/topology_helpers.h"
#include "methods/builtin/sqe.h"
#include "methods/builtin/sqe_system.h"
#include "methods/coordination_links.h"

#include <chargefw/core/molecule.h>
#include <chargefw/features/topology_features.h>
#include <chargefw/parameters/models/parameter_view.h>

#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace chargefw::methods::builtin {
namespace {

// Shifts reference charges, one per atom, uniformly within each connected component so that the
// component sums to the formal charge of its atoms. Charge cannot move between components in
// methods that transfer it only along bonds, so each component keeps this sum. A target charge that
// differs from the total formal charge is then spread over all atoms; for a single component this
// is the uniform shift to the target charge.
// `extra_links` join components as the bonds do (coordination bonds the method moves charge along).
[[nodiscard]] auto component_normalized_charges(
    const core::Molecule& molecule, const features::TopologyFeatures& topology,
    std::vector<double> charges, const double target_charge,
    const std::span<const core::CoordinationBond> extra_links = {}) -> std::vector<double> {
    if (charges.size() != molecule.atom_count()) {
        throw std::logic_error{"reference charge count must match atom count"};
    }
    if (charges.empty()) {
        return charges;
    }
    auto formal_total = 0.0;
    for (const auto& component : features::connected_components(topology, extra_links)) {
        auto reference = 0.0;
        auto formal = 0.0;
        for (const auto atom_index : component) {
            reference += charges[atom_index];
            formal += molecule.atom(atom_index).formal_charge();
        }
        const auto shift = (formal - reference) / static_cast<double>(component.size());
        for (const auto atom_index : component) {
            charges[atom_index] += shift;
        }
        formal_total += formal;
    }
    const auto remainder = (target_charge - formal_total) / static_cast<double>(charges.size());
    if (remainder != 0.0) {
        for (auto& charge : charges) {
            charge += remainder;
        }
    }
    return charges;
}

} // namespace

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
    return {.values =
                component_normalized_charges(molecule, input.topology(), std::move(initial_charges),
                                             input.target_charge(), coordination),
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

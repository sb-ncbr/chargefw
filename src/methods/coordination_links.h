#pragma once

#include <chargefw/core/bond.h>
#include <chargefw/core/molecule.h>
#include <chargefw/parameters/classification/parameter_classification.h>
#include <chargefw/parameters/models/parameter_view.h>

#include <cstddef>
#include <string_view>
#include <vector>

namespace chargefw::methods::detail {

// The coordination bonds of a molecule that the parameter classification matched to a bond entry
// with the coordination classifier, in the molecule's order. Methods that support coordination
// bonds move charge along these as along the molecule's bonds; the others never look at them.
[[nodiscard]] inline auto
matched_coordination_bonds(const core::Molecule& molecule,
                           const parameters::ParameterClassification& classification)
    -> std::vector<core::CoordinationBond> {
    auto result = std::vector<core::CoordinationBond>{};
    const auto& coordination = classification.coordination();
    if (coordination.empty()) {
        return result;
    }
    for (std::size_t index = 0; index < molecule.coordination_bond_count(); ++index) {
        if (coordination.entry(index)) {
            result.push_back(molecule.coordination_bonds()[index]);
        }
    }
    return result;
}

// The value of a bond parameter, such as kappa, for each matched coordination bond, in the order of
// matched_coordination_bonds().
[[nodiscard]] inline auto matched_coordination_values(const core::Molecule& molecule,
                                                      const parameters::ParameterView& parameters,
                                                      const std::string_view name)
    -> std::vector<double> {
    auto result = std::vector<double>{};
    const auto& coordination = parameters.classification().coordination();
    if (coordination.empty()) {
        return result;
    }
    for (std::size_t index = 0; index < molecule.coordination_bond_count(); ++index) {
        if (const auto entry = coordination.entry(index)) {
            result.push_back(parameters.parameter_set().bond().parameter(*entry, name));
        }
    }
    return result;
}

} // namespace chargefw::methods::detail

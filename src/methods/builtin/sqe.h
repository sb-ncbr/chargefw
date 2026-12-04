#pragma once

#include <chargefw/methods/method.h>

#include <span>
#include <vector>

namespace chargefw::methods::builtin {

namespace sqe_core {

[[nodiscard]] auto calculate(const CalculationInput& input,
                             std::span<const double> initial_charge_values = {})
    -> std::vector<double>;

[[nodiscard]] auto estimate(const TargetSize& target, bool initial_charges) -> ResourceEstimate;

} // namespace sqe_core

class SQEMethod final : public Method {
  public:
    [[nodiscard]] auto metadata() const noexcept -> const MethodMetadata& override {
        static constexpr MethodMetadata metadata{
            .id = "sqe",
            .name = "SQE",
            .full_name = "Split-charge Equilibration",
            .publication = "10.1063/1.2346671",
            .notes = "The formal charges of every bonded part must add up to zero, and SQE does "
                     "not use which atoms carry them; use SQE+q0 for charged molecules and for "
                     "neutral ones with charged groups.",
            .priority = 90};

        return metadata;
    }

    [[nodiscard]] auto requirements() const -> MethodRequirements override {
        auto requirements = MethodRequirements{};
        requirements.coordinates = true;
        requirements.bonds = true;
        requirements.atom_parameters = {"electronegativity", "hardness", "width"};
        requirements.bond_parameters = {"kappa"};
        requirements.resources.time = ComplexityTerm::bonds_cubed;
        requirements.resources.memory = ComplexityTerm::atoms_squared_plus_bonds_squared;
        requirements.resources.supports_cutoff = true;
        requirements.resources.supports_cover = true;
        requirements.resources.reduced_charge_policy = ReducedChargePolicy::zero_components;
        requirements.supports_fixed_point_sources = true;
        requirements.supports_coordination_bonds = true;
        return requirements;
    }

    [[nodiscard]] auto option_schema() const noexcept
        -> std::span<const MethodOptionSpec> override {
        return {};
    }

    [[nodiscard]] auto calculate(const CalculationInput& input) const
        -> charges::AtomicCharges override;

    [[nodiscard]] auto estimate(const TargetSize& target, const MethodOptions& options) const
        -> ResourceEstimate override;

  protected:
    auto add_method_specific_prerequisite_issues(const MethodPrerequisiteInput& input,
                                                 PrerequisiteResult& result) const -> void override;

    auto add_classified_prerequisite_issues(const features::PreparedMolecule& prepared_molecule,
                                            std::span<const core::CoordinationBond> matched,
                                            PrerequisiteResult& result) const -> void override;
};

} // namespace chargefw::methods::builtin

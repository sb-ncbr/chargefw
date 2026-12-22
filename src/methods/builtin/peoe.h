#pragma once

#include <chargefw/methods/method.h>

#include <array>
#include <span>

namespace chargefw::methods::builtin {

class PEOEMethod final : public Method {
  public:
    [[nodiscard]] auto metadata() const noexcept -> const MethodMetadata& override {
        static constexpr MethodMetadata metadata{
            .id = "peoe",
            .name = "PEOE",
            .full_name = "Partial Equalization of Orbital Electronegativity",
            .publication = "10.1016/0040-4020(80)80168-2",
            .notes = "With the default initial_charges=zero, the formal charges of every bonded "
                     "part must add up to zero. initial_charges=formal, added by ChargeFW, starts "
                     "from the formal charges and allows charged molecules.",
            .priority = 120};

        return metadata;
    }

    [[nodiscard]] auto requirements() const -> MethodRequirements override {
        auto requirements = MethodRequirements{};
        requirements.bonds = true;
        requirements.common_parameters = {"dampH"};
        requirements.atom_parameters = {"A", "B", "C"};
        requirements.resources.time = ComplexityTerm::atoms_plus_bonds;
        requirements.resources.memory = ComplexityTerm::atoms;
        return requirements;
    }

    [[nodiscard]] auto option_schema() const noexcept
        -> std::span<const MethodOptionSpec> override {
        static const std::array option_schema{
            MethodOptionSpec{.id = "iters",
                             .description = "Number of PEOE iterations",
                             .type = MethodOptionType::integer,
                             .default_value = 6,
                             .choices = {},
                             .minimum = 1,
                             .maximum = 25},
            MethodOptionSpec{.id = "initial_charges",
                             .description = "Atomic charges before PEOE charge transfer",
                             .type = MethodOptionType::string,
                             .default_value = std::string{"zero"},
                             .choices = {std::string{"zero"}, std::string{"formal"}}}};
        return {option_schema.data(), option_schema.size()};
    }

    [[nodiscard]] auto calculate(const CalculationInput& input) const
        -> charges::AtomicCharges override;

    [[nodiscard]] auto estimate(const TargetSize& target, const MethodOptions& options) const
        -> ResourceEstimate override;

  protected:
    auto add_method_specific_prerequisite_issues(const MethodPrerequisiteInput& input,
                                                 PrerequisiteResult& result) const -> void override;
};

} // namespace chargefw::methods::builtin

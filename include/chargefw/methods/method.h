#pragma once

#include <chargefw/charges/atomic_charges.h>
#include <chargefw/core/bond.h>
#include <chargefw/features/prepared_molecule.h>
#include <chargefw/methods/calculation_input.h>
#include <chargefw/methods/method_metadata.h>
#include <chargefw/methods/method_options.h>
#include <chargefw/methods/method_prerequisites.h>
#include <chargefw/methods/method_requirements.h>
#include <chargefw/parameters/classification/parameter_classification.h>

#include <optional>
#include <span>
#include <string_view>
#include <vector>

namespace chargefw::methods {

// The interface of the built-in methods. Only ChargeFW implements it: requests select methods by ID
// from method_registry(), which holds the built-in methods only, so a class derived elsewhere is
// never selected. Later releases may add pure virtual functions.
class Method {
  public:
    Method(const Method&) = delete;
    auto operator=(const Method&) -> Method& = delete;

    Method(Method&&) = delete;
    auto operator=(Method&&) -> Method& = delete;

    virtual ~Method() = default;

    [[nodiscard]] virtual auto metadata() const noexcept -> const MethodMetadata& = 0;

    [[nodiscard]] auto id() const noexcept -> std::string_view {
        return metadata().id;
    }

    [[nodiscard]] virtual auto requirements() const -> MethodRequirements = 0;

    [[nodiscard]] auto requires_parameters() const -> bool;

    [[nodiscard]] virtual auto option_schema() const noexcept
        -> std::span<const MethodOptionSpec> = 0;

    [[nodiscard]] auto check_method_prerequisites(const MethodPrerequisiteInput& input) const
        -> PrerequisiteResult;

    // The checks that depend on which coordination bonds a parameter set matched, for a method
    // that supports coordination bonds; check_method_prerequisites() makes the same checks with
    // every coordination bond, so an answer that no parameter set changes comes from there.
    [[nodiscard]] auto
    check_classified_prerequisites(const features::PreparedMolecule& prepared_molecule,
                                   const parameters::ParameterClassification& classification) const
        -> PrerequisiteResult;

    [[nodiscard]] virtual auto calculate(const CalculationInput& input) const
        -> charges::AtomicCharges = 0;

    // What cutoff and cover keep of the whole molecule in `input`: one charge per atom. A fragment
    // gets the sum of its atoms' reference charges as its total charge, and the final charges of
    // every bonded part add up to the part's reference charges. std::nullopt when the method shares
    // the total charge among all atoms: each atom then gets an equal share of it, and only the
    // whole molecule keeps its total.
    //
    // A method that moves charge only along bonds and supports cutoff or cover must override this.
    // If its values depend on more than each atom alone, such as a sum over a bonded part, its
    // calculate() must also start from input.reference_charges() when they are given, because it
    // would derive other values from a fragment. If either is missing, the charges are wrong and
    // nothing fails.
    [[nodiscard]] virtual auto reference_charges(const CalculationInput& /*input*/) const
        -> std::optional<std::vector<double>> {
        return std::nullopt;
    }

    // Options are validated and complete. The leading-order terms match requirements().resources.
    [[nodiscard]] virtual auto estimate(const TargetSize& target,
                                        const MethodOptions& options) const -> ResourceEstimate = 0;

  protected:
    Method() = default;

    virtual auto add_method_specific_prerequisite_issues(const MethodPrerequisiteInput& input,
                                                         PrerequisiteResult& result) const -> void;

    // Method-specific checks over the bonds and the matched coordination bonds; called only when
    // the molecule has coordination bonds and the method supports them.
    virtual auto
    add_classified_prerequisite_issues(const features::PreparedMolecule& prepared_molecule,
                                       std::span<const core::CoordinationBond> matched,
                                       PrerequisiteResult& result) const -> void;
};

} // namespace chargefw::methods

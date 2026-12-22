#pragma once

#include <chargefw/parameters/classification/parameter_classification.h>
#include <chargefw/parameters/models/parameter_set.h>

#include <string_view>
#include <vector>

namespace chargefw::parameters {

class ParameterView {
  public:
    explicit ParameterView(const ParameterSet& parameter_set,
                           const ParameterClassification& classification);

    explicit ParameterView(const ParameterSet&& parameter_set,
                           const ParameterClassification& classification) = delete;
    explicit ParameterView(const ParameterSet& parameter_set,
                           const ParameterClassification&& classification) = delete;
    explicit ParameterView(const ParameterSet&& parameter_set,
                           const ParameterClassification&& classification) = delete;

    [[nodiscard]] auto parameter_set() const noexcept -> const ParameterSet&;
    [[nodiscard]] auto classification() const noexcept -> const ParameterClassification&;

    [[nodiscard]] auto common(std::string_view name) const -> double;

    // The value of a parameter for every classified atom, or bond, in molecule order; empty when
    // the classification has none.
    [[nodiscard]] auto atom(std::string_view name) const -> std::vector<double>;
    [[nodiscard]] auto bond(std::string_view name) const -> std::vector<double>;

  private:
    const ParameterSet* parameter_set_;
    const ParameterClassification* classification_;
};

} // namespace chargefw::parameters

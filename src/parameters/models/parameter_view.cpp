#include <chargefw/parameters/models/parameter_view.h>

#include <cstddef>
#include <span>
#include <string_view>
#include <vector>

namespace chargefw::parameters {

namespace {

template <typename Parameters>
[[nodiscard]] auto matched_values(const Parameters& parameters,
                                  const std::span<const std::size_t> entry_indices,
                                  const std::string_view name) -> std::vector<double> {
    auto values = std::vector<double>{};
    values.reserve(entry_indices.size());
    for (const auto entry_index : entry_indices) {
        values.push_back(parameters.parameter(entry_index, name));
    }
    return values;
}

} // namespace

ParameterView::ParameterView(const ParameterSet& parameter_set,
                             const ParameterClassification& classification)
    : parameter_set_{&parameter_set}, classification_{&classification} {}

auto ParameterView::parameter_set() const noexcept -> const ParameterSet& {
    return *parameter_set_;
}

auto ParameterView::classification() const noexcept -> const ParameterClassification& {
    return *classification_;
}

auto ParameterView::common(const std::string_view name) const -> double {
    return parameter_set_->common().parameter(name);
}

auto ParameterView::atom(const std::string_view name) const -> std::vector<double> {
    return matched_values(parameter_set_->atom(), classification_->atom().parameter_entry_indices(),
                          name);
}

auto ParameterView::bond(const std::string_view name) const -> std::vector<double> {
    return matched_values(parameter_set_->bond(), classification_->bond().parameter_entry_indices(),
                          name);
}

} // namespace chargefw::parameters

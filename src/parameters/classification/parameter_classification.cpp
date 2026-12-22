#include <chargefw/parameters/classification/parameter_classification.h>

#include "parameters/classification/classification_checks.h"

#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::parameters {
namespace {

auto validate_mapping_size(std::span<const std::size_t> indices, const std::size_t expected_size,
                           const bool mapping_required, const std::string_view context) -> void {
    if (!mapping_required) {
        if (!indices.empty()) {
            throw std::invalid_argument{
                std::string{context} + " classification is present but no parameter entries exist"};
        }
        return;
    }

    if (indices.size() != expected_size) {
        throw std::invalid_argument{std::string{context} +
                                    " classification size does not match molecule"};
    }
}

auto validate_parameter_entry_indices(std::span<const std::size_t> indices,
                                      const std::size_t parameter_entry_count,
                                      const std::string_view context) -> void {
    for (const auto parameter_entry_index : indices) {
        if (parameter_entry_index >= parameter_entry_count) {
            throw std::invalid_argument{std::string{context} +
                                        " classification refers to an unknown parameter entry"};
        }
    }
}

} // namespace

AtomParameterClassification::AtomParameterClassification(
    std::vector<std::size_t> parameter_entry_indices)
    : parameter_entry_indices_{std::move(parameter_entry_indices)} {}

auto AtomParameterClassification::parameter_entry_indices() const noexcept
    -> std::span<const std::size_t> {
    return parameter_entry_indices_;
}

auto AtomParameterClassification::size() const noexcept -> std::size_t {
    return parameter_entry_indices_.size();
}

auto AtomParameterClassification::empty() const noexcept -> bool {
    return parameter_entry_indices_.empty();
}

auto AtomParameterClassification::operator[](const std::size_t atom_index) const noexcept
    -> std::size_t {
    return parameter_entry_indices_[atom_index];
}

auto AtomParameterClassification::at(const std::size_t atom_index) const -> std::size_t {
    return parameter_entry_indices_.at(atom_index);
}

BondParameterClassification::BondParameterClassification(
    std::vector<std::size_t> parameter_entry_indices)
    : parameter_entry_indices_{std::move(parameter_entry_indices)} {}

auto BondParameterClassification::parameter_entry_indices() const noexcept
    -> std::span<const std::size_t> {
    return parameter_entry_indices_;
}

auto BondParameterClassification::size() const noexcept -> std::size_t {
    return parameter_entry_indices_.size();
}

auto BondParameterClassification::empty() const noexcept -> bool {
    return parameter_entry_indices_.empty();
}

auto BondParameterClassification::operator[](const std::size_t bond_index) const noexcept
    -> std::size_t {
    return parameter_entry_indices_[bond_index];
}

auto BondParameterClassification::at(const std::size_t bond_index) const -> std::size_t {
    return parameter_entry_indices_.at(bond_index);
}

CoordinationParameterClassification::CoordinationParameterClassification(
    std::vector<std::optional<std::size_t>> parameter_entry_indices)
    : parameter_entry_indices_{std::move(parameter_entry_indices)} {}

auto CoordinationParameterClassification::parameter_entry_indices() const noexcept
    -> std::span<const std::optional<std::size_t>> {
    return parameter_entry_indices_;
}

auto CoordinationParameterClassification::size() const noexcept -> std::size_t {
    return parameter_entry_indices_.size();
}

auto CoordinationParameterClassification::empty() const noexcept -> bool {
    return parameter_entry_indices_.empty();
}

auto CoordinationParameterClassification::entry(const std::size_t coordination_bond_index) const
    -> std::optional<std::size_t> {
    if (parameter_entry_indices_.empty()) {
        return std::nullopt;
    }
    return parameter_entry_indices_.at(coordination_bond_index);
}

ParameterClassification::ParameterClassification(AtomParameterClassification atom,
                                                 BondParameterClassification bond,
                                                 CoordinationParameterClassification coordination)
    : atom_{std::move(atom)}, bond_{std::move(bond)}, coordination_{std::move(coordination)} {}

auto ParameterClassification::atom() const noexcept -> const AtomParameterClassification& {
    return atom_;
}

auto ParameterClassification::bond() const noexcept -> const BondParameterClassification& {
    return bond_;
}

auto ParameterClassification::coordination() const noexcept
    -> const CoordinationParameterClassification& {
    return coordination_;
}

auto validate_parameter_classification(const core::Molecule& molecule,
                                       const ParameterSet& parameters,
                                       const ParameterClassification& classification) -> void {
    const auto atom_indices = classification.atom().parameter_entry_indices();

    validate_mapping_size(atom_indices, molecule.atom_count(), !parameters.atom().empty(), "atom");
    validate_parameter_entry_indices(atom_indices, parameters.atom().size(), "atom");

    const auto bond_indices = classification.bond().parameter_entry_indices();

    validate_mapping_size(bond_indices, molecule.bond_count(), !parameters.bond().empty(), "bond");
    validate_parameter_entry_indices(bond_indices, parameters.bond().size(), "bond");
    for (const auto entry_index : bond_indices) {
        if (parameters.bond()[entry_index].key.bond.classification ==
            BondParameterClassificationKind::coordination) {
            throw std::invalid_argument{"bond classification refers to a coordination entry"};
        }
    }

    // An empty coordination classification means that no coordination bond matched.
    const auto coordination = classification.coordination().parameter_entry_indices();
    if (coordination.empty()) {
        return;
    }
    if (coordination.size() != molecule.coordination_bond_count()) {
        throw std::invalid_argument{"coordination classification size does not match molecule"};
    }
    for (const auto& entry_index : coordination) {
        if (!entry_index) {
            continue;
        }
        if (*entry_index >= parameters.bond().size()) {
            throw std::invalid_argument{
                "coordination classification refers to an unknown parameter entry"};
        }
        if (parameters.bond()[*entry_index].key.bond.classification !=
            BondParameterClassificationKind::coordination) {
            throw std::invalid_argument{"coordination classification refers to an entry without "
                                        "the coordination classifier"};
        }
    }
}

} // namespace chargefw::parameters

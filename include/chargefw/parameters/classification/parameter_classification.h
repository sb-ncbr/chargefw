#pragma once

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace chargefw::parameters {

class AtomParameterClassification {
  public:
    AtomParameterClassification() = default;

    explicit AtomParameterClassification(std::vector<std::size_t> parameter_entry_indices);

    [[nodiscard]] auto parameter_entry_indices() const noexcept -> std::span<const std::size_t>;

    [[nodiscard]] auto size() const noexcept -> std::size_t;
    [[nodiscard]] auto empty() const noexcept -> bool;

    [[nodiscard]] auto operator[](std::size_t atom_index) const noexcept -> std::size_t;
    [[nodiscard]] auto at(std::size_t atom_index) const -> std::size_t;

  private:
    std::vector<std::size_t> parameter_entry_indices_;
};

class BondParameterClassification {
  public:
    BondParameterClassification() = default;

    explicit BondParameterClassification(std::vector<std::size_t> parameter_entry_indices);

    [[nodiscard]] auto parameter_entry_indices() const noexcept -> std::span<const std::size_t>;

    [[nodiscard]] auto size() const noexcept -> std::size_t;
    [[nodiscard]] auto empty() const noexcept -> bool;

    [[nodiscard]] auto operator[](std::size_t bond_index) const noexcept -> std::size_t;
    [[nodiscard]] auto at(std::size_t bond_index) const -> std::size_t;

  private:
    std::vector<std::size_t> parameter_entry_indices_;
};

// For each coordination bond of the molecule, the bond entry with the coordination classifier that
// it matches, if any. Empty when no coordination bond matched or none was classified.
class CoordinationParameterClassification {
  public:
    CoordinationParameterClassification() = default;

    explicit CoordinationParameterClassification(
        std::vector<std::optional<std::size_t>> parameter_entry_indices);

    [[nodiscard]] auto parameter_entry_indices() const noexcept
        -> std::span<const std::optional<std::size_t>>;

    [[nodiscard]] auto size() const noexcept -> std::size_t;
    [[nodiscard]] auto empty() const noexcept -> bool;

    // The entry of coordination bond `index`; none when the classification is empty.
    [[nodiscard]] auto entry(std::size_t coordination_bond_index) const
        -> std::optional<std::size_t>;

  private:
    std::vector<std::optional<std::size_t>> parameter_entry_indices_;
};

class ParameterClassification {
  public:
    ParameterClassification() = default;

    explicit ParameterClassification(AtomParameterClassification atom,
                                     BondParameterClassification bond = {},
                                     CoordinationParameterClassification coordination = {});

    [[nodiscard]] auto atom() const noexcept -> const AtomParameterClassification&;
    [[nodiscard]] auto bond() const noexcept -> const BondParameterClassification&;
    [[nodiscard]] auto coordination() const noexcept -> const CoordinationParameterClassification&;

  private:
    AtomParameterClassification atom_;
    BondParameterClassification bond_;
    CoordinationParameterClassification coordination_;
};

} // namespace chargefw::parameters

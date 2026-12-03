#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace chargefw::core {
// Upper case, unlike the other public enums, because `double` is a C++ keyword.
enum class BondOrder : std::uint8_t {
    SINGLE = 1,
    DOUBLE = 2,
    TRIPLE = 3,
};

[[nodiscard]] constexpr auto bond_order_value(const BondOrder order) noexcept -> std::uint8_t {
    return static_cast<std::uint8_t>(order);
}

[[nodiscard]] auto bond_order_from_value(int value) -> BondOrder;
[[nodiscard]] auto to_string(BondOrder order) -> std::string_view;

class Bond {
  public:
    explicit Bond(std::size_t first_atom_index, std::size_t second_atom_index,
                  BondOrder order = BondOrder::SINGLE);

    [[nodiscard]] auto first_atom_index() const noexcept -> std::size_t;
    [[nodiscard]] auto second_atom_index() const noexcept -> std::size_t;
    [[nodiscard]] auto order() const noexcept -> BondOrder;

    [[nodiscard]] auto operator==(const Bond&) const -> bool = default;

  private:
    std::size_t first_atom_index_;
    std::size_t second_atom_index_;
    BondOrder order_;
};

// A link that the input records as metal coordination, such as an mmCIF _struct_conn row of type
// metalc. It has no bond order and is not one of the molecule's bonds: atom types, methods, and
// writers that use bonds do not see it.
class CoordinationBond {
  public:
    explicit CoordinationBond(std::size_t first_atom_index, std::size_t second_atom_index);

    [[nodiscard]] auto first_atom_index() const noexcept -> std::size_t;
    [[nodiscard]] auto second_atom_index() const noexcept -> std::size_t;

    [[nodiscard]] auto operator==(const CoordinationBond&) const -> bool = default;

  private:
    std::size_t first_atom_index_;
    std::size_t second_atom_index_;
};

} // namespace chargefw::core

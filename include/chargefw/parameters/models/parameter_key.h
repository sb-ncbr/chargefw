#pragma once

#include <cstdint>
#include <string>
#include <string_view>

namespace chargefw::parameters {

enum class AtomParameterClassificationKind : std::uint8_t {
    plain,
    highest_bond_order,
    bonded_elements,
    bonded_count,
    ionizable_group,
};

// plain and bond_order describe ordinary bonds. coordination describes the molecule's coordination
// bonds (core::Molecule::coordination_bonds()) and matches nothing else; its type is always "*".
enum class BondParameterClassificationKind : std::uint8_t {
    plain,
    bond_order,
    coordination,
};

struct AtomParameterKey {
    int atomic_number = 0;
    AtomParameterClassificationKind classification = AtomParameterClassificationKind::plain;
    std::string type = "*";

    [[nodiscard]] auto operator==(const AtomParameterKey&) const -> bool = default;
};

struct BondTypeKey {
    BondParameterClassificationKind classification = BondParameterClassificationKind::plain;
    std::string type = "*";

    [[nodiscard]] auto operator==(const BondTypeKey&) const -> bool = default;
};

// Equality compares the endpoints in their stored order.
struct BondParameterKey {
    AtomParameterKey first_atom;
    AtomParameterKey second_atom;
    BondTypeKey bond;

    [[nodiscard]] auto operator==(const BondParameterKey&) const -> bool = default;
};

[[nodiscard]] auto atom_classification_kind_from_string(std::string_view value)
    -> AtomParameterClassificationKind;

[[nodiscard]] auto bond_classification_kind_from_string(std::string_view value)
    -> BondParameterClassificationKind;

[[nodiscard]] auto to_string(AtomParameterClassificationKind kind) noexcept -> std::string_view;
[[nodiscard]] auto to_string(BondParameterClassificationKind kind) noexcept -> std::string_view;

} // namespace chargefw::parameters
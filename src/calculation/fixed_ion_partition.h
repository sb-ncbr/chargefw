#pragma once

#include <chargefw/calculation/assessment.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/core/issue_location.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/methods/calculation_input.h>

#include <cstddef>
#include <optional>
#include <span>
#include <vector>

namespace chargefw::calculation::detail {

// The molecules a calculation works on and how to translate its results back to the supplied ones.
// With fixed ions, the calculated molecules are the supplied ones without the ions, which act as
// point charges. Without fixed ions, they are the supplied molecules themselves and every
// translation leaves its argument unchanged, so that callers need not ask which case it is.
class FixedIonPartition {
  public:
    // No fixed ions.
    FixedIonPartition() = default;
    // Throws RequestError for ions that cannot be fixed.
    FixedIonPartition(const core::MoleculeCollection& supplied, const FixedIons& ions);

    [[nodiscard]] auto empty() const noexcept -> bool {
        return molecules_.empty();
    }

    // `supplied`, or the molecules without their ions.
    [[nodiscard]] auto calculated(const core::MoleculeCollection& supplied) const
        -> const core::MoleculeCollection& {
        return empty() ? supplied : calculated_;
    }
    auto calculated(core::MoleculeCollection&& supplied) const = delete;

    // Every fixed ion, in molecule and atom order; nothing without fixed ions.
    [[nodiscard]] auto ions() const -> std::optional<FixedIons>;
    // The fixed ions of a molecule in atom order.
    [[nodiscard]] auto ions(std::size_t molecule) const -> std::span<const FixedAtomCharge>;
    // The same ions as the point charges of one conformer.
    [[nodiscard]] auto point_sources(std::size_t molecule,
                                     std::optional<std::size_t> conformer) const
        -> std::span<const methods::FixedPointSource>;

    // Indices in the supplied molecule of a calculated atom or coordination bond. Bonds keep their
    // indices, because an ion with a bond cannot be fixed.
    [[nodiscard]] auto supplied_atom(std::size_t molecule, std::size_t atom) const -> std::size_t;
    [[nodiscard]] auto supplied_coordination_bond(std::size_t molecule, std::size_t bond) const
        -> std::size_t;
    [[nodiscard]] auto supplied_location(std::size_t molecule, core::IssueLocation location) const
        -> core::IssueLocation;

    // The calculated charges with those of the fixed ions.
    [[nodiscard]] auto with_ions(charges::ChargeSet calculated) const -> charges::ChargeSet;

  private:
    struct Molecule {
        // Supplied indices, ascending. A coordination bond to a fixed ion is left out.
        std::vector<std::size_t> atoms;
        std::vector<std::size_t> coordination_bonds;
        std::vector<FixedAtomCharge> ions;
        std::vector<std::vector<methods::FixedPointSource>> point_sources; // [conformer]
    };

    core::MoleculeCollection calculated_{{}};
    std::vector<Molecule> molecules_;
};

} // namespace chargefw::calculation::detail

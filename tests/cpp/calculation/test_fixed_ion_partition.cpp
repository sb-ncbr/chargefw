#include "support/test_exceptions.h"

#include <chargefw/calculation/request_error.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>

#include "calculation/fixed_ion_partition.h"

#include <snitch/snitch.hpp>

#include <algorithm>
#include <ranges>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace calculation = chargefw::calculation;
namespace core = chargefw::core;

namespace {

struct PartitionInput {
    core::MoleculeCollection molecules;
    calculation::FixedIons fixed_ions;
};

auto make_partition_input(const std::vector<calculation::FixedAtomCharge>& sources)
    -> PartitionInput {
    auto first_affected = core::Molecule{
        std::vector{core::Atom{6, 1, "C0"}, core::Atom{7, 0, "N1"}, core::Atom{12, 2, "Mg2"},
                    core::Atom{8, -1, "O3"}},
        std::vector{core::Bond{3, 0, core::BondOrder::TRIPLE},
                    core::Bond{0, 1, core::BondOrder::SINGLE}},
        {core::Conformer{{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {3.0, 0.0, 0.0}, {2.0, 1.0, 0.0}},
                         "alpha"},
         core::Conformer{{{0.0, 0.0, 1.0}, {1.0, 0.0, 1.0}, {3.0, 0.0, 1.0}, {2.0, 1.0, 1.0}},
                         "beta"}},
        "affected-one",
        {core::CoordinationBond{2, 3}}};
    auto second_affected = core::Molecule{
        std::vector{core::Atom{1, 1, "H0"}, core::Atom{6, 0, "C1"}, core::Atom{7, 0, "N2"},
                    core::Atom{8, -1, "O3"}},
        std::vector{core::Bond{2, 1, core::BondOrder::DOUBLE}},
        {core::Conformer{{{5.0, 0.0, 0.0}, {6.0, 0.0, 0.0}, {7.0, 0.0, 0.0}, {8.0, 0.0, 0.0}},
                         "gamma"},
         core::Conformer{{{5.0, 0.0, 1.0}, {6.0, 0.0, 1.0}, {7.0, 0.0, 1.0}, {8.0, 0.0, 1.0}},
                         "delta"}},
        "affected-three"};
    auto molecules = core::MoleculeCollection{
        std::vector{
            core::Molecule{std::vector{core::Atom{6, 1, "before-C"}, core::Atom{8, -1, "before-O"}},
                           std::vector{core::Bond{1, 0, core::BondOrder::DOUBLE}},
                           {},
                           "unaffected-before"},
            std::move(first_affected),
            core::Molecule{
                std::vector{core::Atom{9, 0, "between-F"}}, {}, {}, "unaffected-between"},
            std::move(second_affected)},
        "named-collection"};
    return {std::move(molecules), calculation::FixedIons{sources}};
}

auto make_active_charge_set() -> chargefw::charges::ChargeSet {
    using chargefw::charges::AtomicCharges;
    using chargefw::charges::ChargeAssignment;
    using chargefw::charges::ChargeTarget;
    return chargefw::charges::ChargeSet{
        "test-method",
        std::vector<ChargeAssignment>{
            {ChargeTarget{3, 1}, AtomicCharges{{10.0, 20.0}}},
            {ChargeTarget{0, std::nullopt}, AtomicCharges{{7.0, 8.0}}},
            {ChargeTarget{1, 0}, AtomicCharges{{-1.0, -2.0, -3.0}}},
            {ChargeTarget{2, std::nullopt}, AtomicCharges{{-4.0}}},
            {ChargeTarget{3, 0}, AtomicCharges{{-10.0, -20.0}}},
            {ChargeTarget{1, 1}, AtomicCharges{{1.0, 2.0, 3.0}}},
        },
        "test-parameters"};
}

} // namespace

TEST_CASE("fixed-ion partition preserves original ordering and owned mappings",
          "[calculation][fixed-ion-partition]") {
    const auto input = make_partition_input({{3, 3, -0.25}, {1, 2, 0.5}, {3, 0, 0.75}});
    const auto partition =
        calculation::detail::FixedIonPartition{input.molecules, input.fixed_ions};

    struct ExpectedTarget {
        std::vector<std::size_t> active_atoms;
        // Sources sorted by original atom index: (atom index, charge).
        std::vector<std::pair<std::size_t, double>> sources;
    };
    const auto expected =
        std::vector<ExpectedTarget>{{.active_atoms = {0, 1}},
                                    {.active_atoms = {0, 1, 3}, .sources = {{2, 0.5}}},
                                    {.active_atoms = {0}},
                                    {.active_atoms = {1, 2}, .sources = {{0, 0.75}, {3, -0.25}}}};

    const auto& calculated = partition.calculated(input.molecules);
    CHECK(calculated.name() == "named-collection");
    REQUIRE(calculated.size() == expected.size());
    const auto same_position = [](const core::Position& a, const core::Position& b) {
        return a.x == b.x && a.y == b.y && a.z == b.z;
    };

    for (std::size_t index = 0; index < expected.size(); ++index) {
        CAPTURE(index);
        const auto& [atoms, sources] = expected[index];
        const auto& original = input.molecules[index];
        const auto& active = calculated[index];
        CHECK(core::total_formal_charge(active) == 0.0);

        // Fixed ions keep their original identity and conformer-local positions.
        const auto ions = partition.ions(index);
        REQUIRE(ions.size() == sources.size());
        for (std::size_t source = 0; source < ions.size(); ++source) {
            CHECK(ions[source].molecule_index == index);
            CHECK(ions[source].atom_index == sources[source].first);
            CHECK(ions[source].charge == sources[source].second);
        }
        for (std::size_t conformer = 0; conformer < original.conformer_count(); ++conformer) {
            const auto points = partition.point_sources(index, conformer);
            REQUIRE(points.size() == ions.size());
            for (std::size_t source = 0; source < ions.size(); ++source) {
                CHECK(points[source].charge == ions[source].charge);
                CHECK(same_position(
                    points[source].position,
                    original.conformer(conformer).positions()[ions[source].atom_index]));
            }
        }

        // Active molecules are the original atoms, bonds, and conformers in active order.
        CHECK(active.name() == original.name());
        REQUIRE(active.atom_count() == atoms.size());
        for (std::size_t atom = 0; atom < active.atom_count(); ++atom) {
            CHECK(partition.supplied_atom(index, atom) == atoms[atom]);
            const auto& source_atom = original.atom(partition.supplied_atom(index, atom));
            CHECK(active.atom(atom).name() == source_atom.name());
            CHECK(active.atom(atom).formal_charge() == source_atom.formal_charge());
        }
        REQUIRE(active.bond_count() == original.bond_count());
        for (std::size_t bond = 0; bond < active.bond_count(); ++bond) {
            const auto& source_bond = original.bond(bond);
            CHECK(partition.supplied_atom(index, active.bond(bond).first_atom_index()) ==
                  source_bond.first_atom_index());
            CHECK(partition.supplied_atom(index, active.bond(bond).second_atom_index()) ==
                  source_bond.second_atom_index());
            CHECK(active.bond(bond).order() == source_bond.order());
        }
        REQUIRE(active.conformer_count() == original.conformer_count());
        for (std::size_t conformer = 0; conformer < active.conformer_count(); ++conformer) {
            CHECK(active.conformer(conformer).name() == original.conformer(conformer).name());
            for (std::size_t atom = 0; atom < active.atom_count(); ++atom) {
                CHECK(same_position(active.conformer(conformer).positions()[atom],
                                    original.conformer(conformer)
                                        .positions()[partition.supplied_atom(index, atom)]));
            }
        }
    }
}

TEST_CASE("fixed-ion partition retains disconnected active components as one target",
          "[calculation][fixed-ion-partition]") {
    const auto molecules = core::MoleculeCollection{std::vector{core::Molecule{
        std::vector{core::Atom{6, 1}, core::Atom{12, 2}, core::Atom{6, 3}, core::Atom{8, 4}},
        std::vector{core::Bond{3, 2}},
        {core::Conformer{{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {2.0, 0.0, 0.0}, {3.0, 0.0, 0.0}}}},
        "disconnected-active"}}};
    const auto fixed_ions = calculation::FixedIons{{{0, 1, 0.75}}};
    const auto partition = calculation::detail::FixedIonPartition{molecules, fixed_ions};

    const auto& calculated = partition.calculated(molecules);
    REQUIRE(calculated.size() == 1);
    CHECK(partition.supplied_atom(0, 0) == 0);
    CHECK(partition.supplied_atom(0, 1) == 2);
    CHECK(partition.supplied_atom(0, 2) == 3);
    CHECK(core::total_formal_charge(calculated[0]) == 8.0);
    CHECK(calculated[0].atom_count() == 3);
    REQUIRE(calculated[0].bond_count() == 1);
    CHECK(calculated[0].bond(0).first_atom_index() == 2);
    CHECK(calculated[0].bond(0).second_atom_index() == 1);
}

TEST_CASE("without fixed ions the supplied molecules are calculated and nothing is translated",
          "[calculation][fixed-ion-partition]") {
    const auto input = make_partition_input({});
    const auto partition =
        calculation::detail::FixedIonPartition{input.molecules, input.fixed_ions};

    CHECK(partition.empty());
    CHECK(&partition.calculated(input.molecules) == &input.molecules);
    CHECK_FALSE(partition.ions().has_value());
    CHECK(partition.ions(1).empty());
    CHECK(partition.point_sources(1, 0).empty());
    CHECK(partition.supplied_atom(1, 2) == 2);
    CHECK(partition.supplied_coordination_bond(1, 0) == 0);
}

TEST_CASE("fixed-charge reassembly scatters active charges and preserves assignment metadata",
          "[calculation][fixed-ion-partition]") {
    const auto result = [] {
        auto input = make_partition_input({{3, 3, -0.25}, {1, 2, 0.5}, {3, 0, 0.75}});
        const auto partition =
            calculation::detail::FixedIonPartition{input.molecules, input.fixed_ions};
        const auto active_charges = make_active_charge_set();
        const auto reassembled = partition.with_ions(active_charges);

        return reassembled;
    }();

    CHECK(result.method_id() == "test-method");
    REQUIRE(result.parameter_set_id().has_value());
    CHECK(*result.parameter_set_id() == "test-parameters");
    REQUIRE(result.size() == 6);

    const auto expected = chargefw::charges::ChargeSet{
        "test-method",
        {{chargefw::charges::ChargeTarget{3, 1},
          chargefw::charges::AtomicCharges{{0.75, 10.0, 20.0, -0.25}}},
         {chargefw::charges::ChargeTarget{0, std::nullopt},
          chargefw::charges::AtomicCharges{{7.0, 8.0}}},
         {chargefw::charges::ChargeTarget{1, 0},
          chargefw::charges::AtomicCharges{{-1.0, -2.0, 0.5, -3.0}}},
         {chargefw::charges::ChargeTarget{2, std::nullopt},
          chargefw::charges::AtomicCharges{{-4.0}}},
         {chargefw::charges::ChargeTarget{3, 0},
          chargefw::charges::AtomicCharges{{0.75, -10.0, -20.0, -0.25}}},
         {chargefw::charges::ChargeTarget{1, 1},
          chargefw::charges::AtomicCharges{{1.0, 2.0, 0.5, 3.0}}}},
    };
    for (std::size_t index = 0; index < expected.size(); ++index) {
        CAPTURE(index);
        const auto& actual = result.assignment(index);
        const auto& reference = expected.assignment(index);
        CHECK(actual.target.molecule_index == reference.target.molecule_index);
        CHECK(actual.target.conformer_index == reference.target.conformer_index);
        CHECK(std::ranges::equal(actual.charges.values(), reference.charges.values()));
    }
}

TEST_CASE("fixed-charge reassembly supports identity partitions and absent parameter IDs",
          "[calculation][fixed-ion-partition]") {
    auto input = make_partition_input({});
    const auto partition =
        calculation::detail::FixedIonPartition{input.molecules, input.fixed_ions};
    const auto active = chargefw::charges::ChargeSet{
        "identity-method",
        {{chargefw::charges::ChargeTarget{1, std::nullopt},
          chargefw::charges::AtomicCharges{{1.0, 2.0, 3.0, 4.0}}}},
    };
    const auto result = partition.with_ions(active);

    CHECK(result.method_id() == "identity-method");
    CHECK_FALSE(result.parameter_set_id().has_value());
    REQUIRE(result.size() == 1);
    CHECK(result.assignment(0).target.molecule_index == 1);
    CHECK_FALSE(result.assignment(0).target.conformer_index.has_value());
    CHECK(std::ranges::equal(result.assignment(0).charges.values(),
                             std::vector<double>{1.0, 2.0, 3.0, 4.0}));
}

TEST_CASE("fixed-charge reassembly rejects target and active-size mismatches",
          "[calculation][fixed-ion-partition]") {
    auto input = make_partition_input({{1, 2, 0.5}});
    const auto partition =
        calculation::detail::FixedIonPartition{input.molecules, input.fixed_ions};
    const auto wrong_size = chargefw::charges::ChargeSet{
        "test-method",
        {{chargefw::charges::ChargeTarget{1, std::nullopt},
          chargefw::charges::AtomicCharges{{1.0, 2.0}}}},
    };
    CHECK_THROWS_AS(partition.with_ions(wrong_size), std::logic_error);

    const auto wrong_target = chargefw::charges::ChargeSet{
        "test-method",
        {{chargefw::charges::ChargeTarget{99, std::nullopt}, chargefw::charges::AtomicCharges{{}}}},
    };
    CHECK_THROWS_AS(partition.with_ions(wrong_target), std::out_of_range);
}

TEST_CASE("fixed-ion partition factory shares source validation",
          "[calculation][fixed-ion-partition]") {
    const auto unbonded = core::MoleculeCollection{
        std::vector{core::Molecule{std::vector{core::Atom{6}, core::Atom{6}},
                                   {},
                                   {core::Conformer{{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}}}}}};
    const auto bonded = core::MoleculeCollection{
        std::vector{core::Molecule{std::vector{core::Atom{6}, core::Atom{6}},
                                   std::vector{core::Bond{0, 1}},
                                   {core::Conformer{{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}}}}}}};
    const auto fixed_ions = calculation::FixedIons{{{0, 0, 1.0}}};

    CHECK_THROWS_AS(
        calculation::detail::FixedIonPartition(unbonded, calculation::FixedIons{{{1, 0, 1.0}}}),
        calculation::RequestError);
    const auto refused = chargefw::test::thrown<calculation::RequestError>(
        [&] { static_cast<void>(calculation::detail::FixedIonPartition(bonded, fixed_ions)); });
    REQUIRE(refused.has_value());
    CHECK(refused->kind() == calculation::RequestErrorKind::invalid_fixed_ions);
    const auto coincident = core::MoleculeCollection{
        std::vector{core::Molecule{std::vector{core::Atom{6}, core::Atom{6}},
                                   {},
                                   {core::Conformer{{{0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}}}}}}};
    CHECK_THROWS_AS(calculation::detail::FixedIonPartition(coincident, fixed_ions),
                    calculation::RequestError);
}

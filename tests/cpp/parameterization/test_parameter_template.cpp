#include "support/test_molecules.h"
#include "support/test_parameters.h"

#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/features/prepared_molecule_collection.h>
#include <chargefw/parameterization/parameter_template.h>
#include <chargefw/parameterization/parameter_vector.h>
#include <chargefw/parameters/classification/parameter_classifier.h>
#include <chargefw/parameters/models/parameter_key.h>

#include <array>
#include <cstddef>
#include <optional>
#include <snitch/snitch.hpp>
#include <stdexcept>
#include <utility>
#include <vector>

namespace core = chargefw::core;
namespace features = chargefw::features;
namespace parameterization = chargefw::parameterization;
namespace parameters = chargefw::parameters;
using parameters::AtomParameterClassificationKind;
using parameters::BondParameterClassificationKind;

namespace {

auto make_formaldehyde() -> core::Molecule {
    return core::Molecule{{core::Atom{6, 0, "C"}, core::Atom{8, 0, "O"}, core::Atom{1, 0, "H1"},
                           core::Atom{1, 0, "H2"}},
                          {core::Bond{0, 1, core::BondOrder::DOUBLE},
                           core::Bond{0, 2, core::BondOrder::SINGLE},
                           core::Bond{3, 0, core::BondOrder::SINGLE}},
                          {},
                          "formaldehyde"};
}

auto make_collection() -> core::MoleculeCollection {
    return core::MoleculeCollection{
        std::vector{chargefw::test::make_water_graph(), make_formaldehyde()}, "training"};
}

auto sqe_names() -> parameterization::ParameterNames {
    return {.atom = {"electronegativity", "hardness"}, .bond = {"kappa"}};
}

} // namespace

TEST_CASE("parameter template has one zero entry per occurring type, in key order",
          "[parameters][parameter-template]") {
    const auto collection = make_collection();
    const auto prepared = features::PreparedMoleculeCollection{collection};

    const auto set = parameterization::make_parameter_template(
        prepared, sqe_names(), AtomParameterClassificationKind::highest_bond_order,
        BondParameterClassificationKind::bond_order, {.id = "template", .method_id = "sqe"});

    using chargefw::test::hbo_atom_key;
    const auto expected_atoms = std::vector{hbo_atom_key(1, "1"), hbo_atom_key(6, "2"),
                                            hbo_atom_key(8, "1"), hbo_atom_key(8, "2")};
    REQUIRE(set.atom().size() == expected_atoms.size());
    for (std::size_t index = 0; index < expected_atoms.size(); ++index) {
        CHECK(set.atom()[index].key == expected_atoms[index]);
    }

    const auto bond_key = [](parameters::AtomParameterKey first,
                             parameters::AtomParameterKey second, std::string type) {
        return parameters::BondParameterKey{
            .first_atom = std::move(first),
            .second_atom = std::move(second),
            .bond = {.classification = BondParameterClassificationKind::bond_order,
                     .type = std::move(type)}};
    };
    // Each bond appears once, with the smaller atom key first, whatever its order in the molecule.
    const auto expected_bonds =
        std::vector{bond_key(hbo_atom_key(1, "1"), hbo_atom_key(6, "2"), "1"),
                    bond_key(hbo_atom_key(1, "1"), hbo_atom_key(8, "1"), "1"),
                    bond_key(hbo_atom_key(6, "2"), hbo_atom_key(8, "2"), "2")};
    REQUIRE(set.bond().size() == expected_bonds.size());
    for (std::size_t index = 0; index < expected_bonds.size(); ++index) {
        CHECK(set.bond()[index].key == expected_bonds[index]);
    }

    CHECK(set.method_id() == "sqe");
    CHECK(set.common().empty());
    CHECK(parameterization::parameter_values(set) == std::vector<double>(4 * 2 + 3 * 1, 0.0));
}

TEST_CASE("parameter template matches every atom and bond of its molecules",
          "[parameters][parameter-template]") {
    const auto collection = make_collection();
    const auto prepared = features::PreparedMoleculeCollection{collection};

    for (const auto& [atom_types, bond_types] :
         std::array{std::pair{AtomParameterClassificationKind::plain,
                              BondParameterClassificationKind::plain},
                    std::pair{AtomParameterClassificationKind::highest_bond_order,
                              BondParameterClassificationKind::bond_order},
                    std::pair{AtomParameterClassificationKind::bonded_elements,
                              BondParameterClassificationKind::bond_order}}) {
        CAPTURE(parameters::to_string(atom_types), parameters::to_string(bond_types));
        const auto set = parameterization::make_parameter_template(
            prepared, sqe_names(), atom_types, bond_types, {.id = "template", .method_id = "sqe"});

        for (const auto& molecule : prepared.molecules()) {
            CAPTURE(molecule.molecule().name());
            const auto result = parameters::try_classify_parameters(molecule.topology(), set);
            CHECK(static_cast<bool>(result));
        }
    }
}

TEST_CASE("parameter template puts group entries in front only when asked",
          "[parameters][parameter-template]") {
    // Acetate CH3COO- and methanethiolate CH3S-, whose O and S are in groups, and acetic acid,
    // whose oxygens are not.
    const auto single = [](const std::size_t first, const std::size_t second) {
        return core::Bond{first, second, core::BondOrder::SINGLE};
    };
    const auto acetate =
        core::Molecule{{core::Atom{6, 0, "C1"}, core::Atom{6, 0, "C2"}, core::Atom{8, 0, "O1"},
                        core::Atom{8, -1, "O2"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
                        core::Atom{1, 0, "H3"}},
                       {single(0, 1), core::Bond{1, 2, core::BondOrder::DOUBLE}, single(1, 3),
                        single(0, 4), single(0, 5), single(0, 6)},
                       {},
                       "acetate"};
    const auto acetic_acid =
        core::Molecule{{core::Atom{6, 0, "C1"}, core::Atom{6, 0, "C2"}, core::Atom{8, 0, "O1"},
                        core::Atom{8, 0, "O2"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
                        core::Atom{1, 0, "H3"}, core::Atom{1, 0, "HO"}},
                       {single(0, 1), core::Bond{1, 2, core::BondOrder::DOUBLE}, single(1, 3),
                        single(0, 4), single(0, 5), single(0, 6), single(3, 7)},
                       {},
                       "acetic acid"};
    const auto thiolate =
        core::Molecule{{core::Atom{6, 0, "C"}, core::Atom{16, -1, "S"}, core::Atom{1, 0, "H1"},
                        core::Atom{1, 0, "H2"}, core::Atom{1, 0, "H3"}},
                       {single(0, 1), single(0, 2), single(0, 3), single(0, 4)},
                       {},
                       "methanethiolate"};
    const auto collection =
        core::MoleculeCollection{std::vector{acetate, acetic_acid, thiolate}, "training"};
    const auto prepared = features::PreparedMoleculeCollection{collection};
    using Kind = AtomParameterClassificationKind;
    const auto make = [&](const Kind atom_types, const bool groups) {
        return parameterization::make_parameter_template(
            prepared, sqe_names(), atom_types, BondParameterClassificationKind::plain,
            {.id = "template", .method_id = "sqe"}, false, groups);
    };

    // The group entries come first; atoms of groups get no bonded entry (S/C occurs only as the
    // thiolate), and bond entries use the bonded types.
    const auto grouped = make(Kind::bonded_elements, true);
    REQUIRE(grouped.atom().size() >= 2);
    CHECK(grouped.atom()[0].key ==
          chargefw::test::atom_key(8, Kind::ionizable_group, "carboxylate"));
    CHECK(grouped.atom()[1].key == chargefw::test::atom_key(16, Kind::ionizable_group, "thiolate"));
    for (std::size_t index = 2; index < grouped.atom().size(); ++index) {
        CHECK(grouped.atom()[index].key.classification == Kind::bonded_elements);
        CHECK(grouped.atom()[index].key.atomic_number != 16);
    }
    for (const auto& entry : grouped.bond().entries()) {
        CHECK(entry.key.first_atom.classification == Kind::bonded_elements);
        CHECK(entry.key.second_atom.classification == Kind::bonded_elements);
    }
    for (const auto& molecule : prepared.molecules()) {
        CAPTURE(molecule.molecule().name());
        CHECK(static_cast<bool>(parameters::try_classify_parameters(molecule.topology(), grouped)));
    }
    const auto& acetate_topology = prepared.molecules().front().topology();
    const auto classification = parameters::classify_parameters(acetate_topology, grouped);
    CHECK(classification.atom()[2] == 0);
    CHECK(classification.atom()[3] == 0);

    const auto ungrouped = make(Kind::bonded_elements, false);
    for (const auto& entry : ungrouped.atom().entries()) {
        CHECK(entry.key.classification == Kind::bonded_elements);
    }
    // Groups change only the atom entries.
    REQUIRE_FALSE(grouped.bond().empty());
    REQUIRE(grouped.bond().size() == ungrouped.bond().size());
    for (std::size_t index = 0; index < grouped.bond().size(); ++index) {
        CHECK(grouped.bond()[index].key == ungrouped.bond()[index].key);
    }

    // The group classifier types only the atoms of groups, so it cannot make a template alone.
    CHECK_THROWS_AS(make(Kind::ionizable_group, false), std::invalid_argument);
    CHECK_THROWS_AS(make(Kind::ionizable_group, true), std::invalid_argument);
}

TEST_CASE("parameter template makes only the sections it has names for",
          "[parameters][parameter-template]") {
    const auto collection = make_collection();
    const auto prepared = features::PreparedMoleculeCollection{collection};

    const auto set = parameterization::make_parameter_template(
        prepared, {.common = {"kappa"}, .atom = {"A", "B"}}, AtomParameterClassificationKind::plain,
        BondParameterClassificationKind::plain, {.id = "template", .method_id = "eem"});

    CHECK(set.common().size() == 1);
    CHECK(set.atom().size() == 3); // H, C, O
    CHECK(set.bond().empty());
}

TEST_CASE("parameter template has coordination entries only when asked",
          "[parameters][parameter-template]") {
    // A water whose oxygen coordinates a zinc ion.
    const auto collection = core::MoleculeCollection{
        std::vector{core::Molecule{{core::Atom{8, 0, "O"}, core::Atom{1, 0, "H1"},
                                    core::Atom{1, 0, "H2"}, core::Atom{30, 2, "ZN"}},
                                   {core::Bond{0, 1}, core::Bond{0, 2}},
                                   {},
                                   "hydrated zinc",
                                   {core::CoordinationBond{3, 0}}}},
        "training"};
    const auto prepared = features::PreparedMoleculeCollection{collection};
    const auto make = [&](const bool coordination_bonds) {
        return parameterization::make_parameter_template(
            prepared, sqe_names(), AtomParameterClassificationKind::bonded_elements,
            BondParameterClassificationKind::plain, {.id = "template", .method_id = "sqe"},
            coordination_bonds);
    };
    const auto& topology = prepared.molecules().front().topology();

    const auto without = make(false);
    CHECK(without.bond().size() == 1);
    CHECK(parameters::classify_parameters(topology, without).coordination().empty());

    // The atom types of the coordination entry come from the bonds alone: the oxygen is bonded to
    // two hydrogens and the zinc to nothing.
    const auto with = make(true);
    REQUIRE(with.bond().size() == 2);
    using Kind = AtomParameterClassificationKind;
    const auto expected = parameters::BondParameterKey{
        .first_atom = chargefw::test::atom_key(8, Kind::bonded_elements, "HH"),
        .second_atom = chargefw::test::atom_key(30, Kind::bonded_elements, ""),
        .bond = {.classification = BondParameterClassificationKind::coordination, .type = "*"}};
    CHECK(with.bond()[1].key == expected);
    const auto classification = parameters::classify_parameters(topology, with);
    CHECK(classification.coordination().entry(0) == std::optional<std::size_t>{1});

    const auto with_coordination_bond_types = [&] {
        static_cast<void>(parameterization::make_parameter_template(
            prepared, sqe_names(), AtomParameterClassificationKind::plain,
            BondParameterClassificationKind::coordination, {.id = "template", .method_id = "sqe"},
            true));
    };
    CHECK_THROWS_AS(with_coordination_bond_types(), std::invalid_argument);
}

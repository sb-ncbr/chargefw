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

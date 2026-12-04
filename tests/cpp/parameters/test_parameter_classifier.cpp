#include "support/test_molecules.h"
#include "support/test_parameters.h"

#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/molecule.h>
#include <chargefw/features/topology_features.h>
#include <chargefw/parameters/classification/parameter_classifier.h>
#include <chargefw/parameters/models/atom_parameters.h>
#include <chargefw/parameters/models/bond_parameters.h>
#include <chargefw/parameters/models/parameter_key.h>
#include <chargefw/parameters/models/parameter_set.h>
#include <chargefw/parameters/models/parameter_set_metadata.h>

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <snitch/snitch.hpp>

namespace core = chargefw::core;
namespace features = chargefw::features;
namespace parameters = chargefw::parameters;

namespace {

auto test_metadata() -> parameters::ParameterSetMetadata {
    return {.id = "test-parameters", .method_id = "test-method", .name = "Test parameters"};
}

auto bond_type_key(const parameters::BondParameterClassificationKind classification,
                   std::string type) -> parameters::BondTypeKey {
    return {.classification = classification, .type = std::move(type)};
}

auto classify(const core::Molecule& molecule, const parameters::ParameterSet& parameter_set)
    -> parameters::ParameterClassification {
    const features::TopologyFeatures topology{molecule};

    return parameters::classify_parameters(topology, parameter_set);
}

auto make_c_cl_f_h_fragment() -> core::Molecule {
    std::vector atoms{core::Atom{6, 0, "C"}, core::Atom{17, 0, "Cl"}, core::Atom{9, 0, "F"},
                      core::Atom{1, 0, "H"}};

    std::vector bonds{core::Bond{0, 1, core::BondOrder::SINGLE},
                      core::Bond{0, 2, core::BondOrder::SINGLE},
                      core::Bond{0, 3, core::BondOrder::SINGLE}};

    return core::Molecule{std::move(atoms), std::move(bonds), {}, "c-cl-f-h"};
}

auto make_carbonyl() -> core::Molecule {
    return core::Molecule{{core::Atom{6, 0, "C"}, core::Atom{8, 0, "O"}},
                          {core::Bond{0, 1, core::BondOrder::DOUBLE}},
                          {},
                          "carbonyl"};
}

auto make_lone_oxygen() -> core::Molecule {
    return core::Molecule{{core::Atom{8, 0, "O"}}, {}, {}, "lone-oxygen"};
}

} // namespace

TEST_CASE("parameter classifier maps water atoms and bonds to parameter entries",
          "[parameters][classifier]") {
    const auto water = chargefw::test::make_water();

    const parameters::ParameterSet water_parameters{
        test_metadata(),
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  1, parameters::AtomParameterClassificationKind::bonded_elements, "O"),
              .parameters = {{.name = "value", .value = 1.0}}},
             {.key = chargefw::test::atom_key(
                  8, parameters::AtomParameterClassificationKind::bonded_elements, "HH"),
              .parameters = {{.name = "value", .value = 2.0}}}}},
        parameters::BondParameters{
            {{.key = {.first_atom = chargefw::test::atom_key(
                          1, parameters::AtomParameterClassificationKind::bonded_elements, "O"),
                      .second_atom = chargefw::test::atom_key(
                          8, parameters::AtomParameterClassificationKind::bonded_elements, "HH"),
                      .bond = bond_type_key(parameters::BondParameterClassificationKind::bond_order,
                                            "1")},
              .parameters = {{.name = "value", .value = 3.0}}}}}};

    const auto water_classification = classify(water, water_parameters);

    REQUIRE(water_classification.atom().size() == 3);
    CHECK(water_classification.atom()[0] == 1);
    CHECK(water_classification.atom()[1] == 0);
    CHECK(water_classification.atom()[2] == 0);

    REQUIRE(water_classification.bond().size() == 2);
    CHECK(water_classification.bond()[0] == 0);
    CHECK(water_classification.bond()[1] == 0);
}

TEST_CASE("parameter classifier maps mixed element fragment atoms", "[parameters][classifier]") {
    const auto mixed = make_c_cl_f_h_fragment();

    const parameters::ParameterSet mixed_parameters{
        test_metadata(),
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  6, parameters::AtomParameterClassificationKind::bonded_elements, "ClFH"),
              .parameters = {{.name = "value", .value = 1.0}}},
             {.key = chargefw::test::atom_key(
                  17, parameters::AtomParameterClassificationKind::bonded_elements, "C"),
              .parameters = {{.name = "value", .value = 2.0}}},
             {.key = chargefw::test::atom_key(
                  9, parameters::AtomParameterClassificationKind::bonded_elements, "C"),
              .parameters = {{.name = "value", .value = 3.0}}},
             {.key = chargefw::test::atom_key(
                  1, parameters::AtomParameterClassificationKind::bonded_elements, "C"),
              .parameters = {{.name = "value", .value = 4.0}}}}}};

    const auto mixed_classification = classify(mixed, mixed_parameters);

    REQUIRE(mixed_classification.atom().size() == 4);
    CHECK(mixed_classification.atom()[0] == 0);
    CHECK(mixed_classification.atom()[1] == 1);
    CHECK(mixed_classification.atom()[2] == 2);
    CHECK(mixed_classification.atom()[3] == 3);
}

TEST_CASE("parameter classifier types atoms by their number of bonded atoms",
          "[parameters][classifier]") {
    const auto mixed = make_c_cl_f_h_fragment();
    const auto degree = parameters::AtomParameterClassificationKind::bonded_count;
    const auto plain = parameters::BondParameterClassificationKind::plain;

    // A detailed entry that matches nothing, then neighbour counts, then a wildcard element: the
    // first matching entry wins, so the order of the entries is the order of the fallbacks.
    const parameters::ParameterSet parameter_set{
        test_metadata(),
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(
                  6, parameters::AtomParameterClassificationKind::bonded_elements, "CCH"),
              .parameters = {{.name = "value", .value = 1.0}}},
             {.key = chargefw::test::atom_key(6, degree, "3"),
              .parameters = {{.name = "value", .value = 2.0}}},
             {.key = chargefw::test::atom_key(0, degree, "1"),
              .parameters = {{.name = "value", .value = 3.0}}}}},
        parameters::BondParameters{
            {{.key = {.first_atom = chargefw::test::atom_key(17, degree, "1"),
                      .second_atom = chargefw::test::atom_key(6, degree, "3"),
                      .bond = bond_type_key(plain, "*")},
              .parameters = {{.name = "value", .value = 4.0}}},
             {.key = {.first_atom = chargefw::test::plain_atom_key(0),
                      .second_atom = chargefw::test::plain_atom_key(0),
                      .bond = bond_type_key(plain, "*")},
              .parameters = {{.name = "value", .value = 5.0}}}}}};

    const auto classification = classify(mixed, parameter_set);

    REQUIRE(classification.atom().size() == 4);
    CHECK(classification.atom()[0] == 1);
    CHECK(classification.atom()[1] == 2);
    CHECK(classification.atom()[2] == 2);
    CHECK(classification.atom()[3] == 2);

    REQUIRE(classification.bond().size() == 3);
    CHECK(classification.bond()[0] == 0);
    CHECK(classification.bond()[1] == 1);
    CHECK(classification.bond()[2] == 1);

    const parameters::ParameterSet lone_parameters{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::atom_key(8, degree, "0"),
                                     .parameters = {{.name = "value", .value = 1.0}}}}}};
    CHECK(classify(make_lone_oxygen(), lone_parameters).atom()[0] == 0);

    // The count of bonded atoms, not the sum of bond orders: both atoms of a double bond have one.
    const parameters::ParameterSet carbonyl_parameters{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::atom_key(0, degree, "2"),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::atom_key(0, degree, "1"),
                                     .parameters = {{.name = "value", .value = 2.0}}}}}};
    const auto carbonyl = classify(make_carbonyl(), carbonyl_parameters);
    CHECK(carbonyl.atom()[0] == 1);
    CHECK(carbonyl.atom()[1] == 1);
}

TEST_CASE("parameter classifier types the atoms of ionized groups from connectivity",
          "[parameters][classifier]") {
    // Acetate drawn with the negative charge on either oxygen, or with neither a double bond nor a
    // charge (the classifier reads neither); acetic acid with one C=O and the OH.
    const auto acetate = [](const int first_charge, const int second_charge) {
        return core::Molecule{
            {core::Atom{6, 0, "C1"}, core::Atom{6, 0, "C2"}, core::Atom{8, first_charge, "O1"},
             core::Atom{8, second_charge, "O2"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
             core::Atom{1, 0, "H3"}},
            {core::Bond{0, 1, core::BondOrder::SINGLE},
             core::Bond{1, 2,
                        first_charge == 0 ? core::BondOrder::DOUBLE : core::BondOrder::SINGLE},
             core::Bond{1, 3,
                        second_charge == 0 ? core::BondOrder::DOUBLE : core::BondOrder::SINGLE},
             core::Bond{0, 4, core::BondOrder::SINGLE}, core::Bond{0, 5, core::BondOrder::SINGLE},
             core::Bond{0, 6, core::BondOrder::SINGLE}},
            {},
            "acetate"};
    };
    const auto acetate_molecule = acetate(0, -1);
    std::vector acid_atoms(acetate_molecule.atoms().begin(), acetate_molecule.atoms().end());
    std::vector acid_bonds(acetate_molecule.bonds().begin(), acetate_molecule.bonds().end());
    acid_atoms[3] = core::Atom{8, 0, "O2"};
    acid_atoms.emplace_back(1, 0, "HO");
    acid_bonds.emplace_back(3, 7, core::BondOrder::SINGLE);
    const core::Molecule acetic_acid{
        std::move(acid_atoms), std::move(acid_bonds), {}, "acetic-acid"};

    // Guanidinium, C(NH2)3+; neutral guanidine, HN=C(NH2)2; methanethiolate, CH3S-; and, in no
    // group, methanethiol CH3SH, thioformaldehyde H2C=S, and methanedithiolate CH2(S-)2, whose
    // carbon has two terminal sulfurs.
    const core::Molecule guanidinium{
        {core::Atom{6, 0, "C"}, core::Atom{7, 1, "N1"}, core::Atom{7, 0, "N2"},
         core::Atom{7, 0, "N3"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
         core::Atom{1, 0, "H3"}, core::Atom{1, 0, "H4"}, core::Atom{1, 0, "H5"},
         core::Atom{1, 0, "H6"}},
        {core::Bond{0, 1, core::BondOrder::DOUBLE}, core::Bond{0, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{1, 4, core::BondOrder::SINGLE},
         core::Bond{1, 5, core::BondOrder::SINGLE}, core::Bond{2, 6, core::BondOrder::SINGLE},
         core::Bond{2, 7, core::BondOrder::SINGLE}, core::Bond{3, 8, core::BondOrder::SINGLE},
         core::Bond{3, 9, core::BondOrder::SINGLE}},
        {},
        "guanidinium"};
    const core::Molecule guanidine{
        {core::Atom{6, 0, "C"}, core::Atom{7, 0, "N1"}, core::Atom{7, 0, "N2"},
         core::Atom{7, 0, "N3"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
         core::Atom{1, 0, "H3"}, core::Atom{1, 0, "H4"}, core::Atom{1, 0, "H5"}},
        {core::Bond{0, 1, core::BondOrder::DOUBLE}, core::Bond{0, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{1, 4, core::BondOrder::SINGLE},
         core::Bond{2, 5, core::BondOrder::SINGLE}, core::Bond{2, 6, core::BondOrder::SINGLE},
         core::Bond{3, 7, core::BondOrder::SINGLE}, core::Bond{3, 8, core::BondOrder::SINGLE}},
        {},
        "guanidine"};
    const core::Molecule thiolate{
        {core::Atom{6, 0, "C"}, core::Atom{16, -1, "S"}, core::Atom{1, 0, "H1"},
         core::Atom{1, 0, "H2"}, core::Atom{1, 0, "H3"}},
        {core::Bond{0, 1, core::BondOrder::SINGLE}, core::Bond{0, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{0, 4, core::BondOrder::SINGLE}},
        {},
        "methanethiolate"};
    // Ethanethiolate as in cysteine: the sulfur on a CH2, drawn without a formal charge (the
    // classifier reads none).
    const core::Molecule ethanethiolate{
        {core::Atom{6, 0, "C1"}, core::Atom{6, 0, "C2"}, core::Atom{16, 0, "S"},
         core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"}, core::Atom{1, 0, "H3"},
         core::Atom{1, 0, "H4"}, core::Atom{1, 0, "H5"}},
        {core::Bond{0, 1, core::BondOrder::SINGLE}, core::Bond{1, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{0, 4, core::BondOrder::SINGLE},
         core::Bond{0, 5, core::BondOrder::SINGLE}, core::Bond{1, 6, core::BondOrder::SINGLE},
         core::Bond{1, 7, core::BondOrder::SINGLE}},
        {},
        "ethanethiolate"};
    const core::Molecule thiol{
        {core::Atom{6, 0, "C"}, core::Atom{16, 0, "S"}, core::Atom{1, 0, "H1"},
         core::Atom{1, 0, "H2"}, core::Atom{1, 0, "H3"}, core::Atom{1, 0, "HS"}},
        {core::Bond{0, 1, core::BondOrder::SINGLE}, core::Bond{0, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{0, 4, core::BondOrder::SINGLE},
         core::Bond{1, 5, core::BondOrder::SINGLE}},
        {},
        "methanethiol"};
    const core::Molecule thiocarbonyl{{core::Atom{6, 0, "C"}, core::Atom{16, 0, "S"},
                                       core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"}},
                                      {core::Bond{0, 1, core::BondOrder::DOUBLE},
                                       core::Bond{0, 2, core::BondOrder::SINGLE},
                                       core::Bond{0, 3, core::BondOrder::SINGLE}},
                                      {},
                                      "thioformaldehyde"};
    const core::Molecule dithiolate{
        {core::Atom{6, 0, "C"}, core::Atom{16, -1, "S1"}, core::Atom{16, -1, "S2"},
         core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"}},
        {core::Bond{0, 1, core::BondOrder::SINGLE}, core::Bond{0, 2, core::BondOrder::SINGLE},
         core::Bond{0, 3, core::BondOrder::SINGLE}, core::Bond{0, 4, core::BondOrder::SINGLE}},
        {},
        "methanedithiolate"};

    // An atom in no group has no group type, so no group entry matches it and it falls through to
    // the entry behind.
    const auto group = parameters::AtomParameterClassificationKind::ionizable_group;
    const auto group_entries = std::vector<parameters::AtomParameterEntry>{
        {.key = chargefw::test::atom_key(8, group, "carboxylate"),
         .parameters = {{.name = "value", .value = 1.0}}},
        {.key = chargefw::test::atom_key(7, group, "guanidinium"),
         .parameters = {{.name = "value", .value = 2.0}}},
        {.key = chargefw::test::atom_key(16, group, "thiolate"),
         .parameters = {{.name = "value", .value = 3.0}}}};
    auto entries = group_entries;
    entries.push_back({.key = chargefw::test::plain_atom_key(0),
                       .parameters = {{.name = "value", .value = 4.0}}});
    const parameters::ParameterSet parameter_set{
        test_metadata(), {}, parameters::AtomParameters{std::move(entries)}};

    std::vector undrawn_atoms(acetate_molecule.atoms().begin(), acetate_molecule.atoms().end());
    undrawn_atoms[3] = core::Atom{8, 0, "O2"};
    auto undrawn_bonds =
        std::vector(acetate_molecule.bonds().begin(), acetate_molecule.bonds().end());
    undrawn_bonds[1] = core::Bond{1, 2, core::BondOrder::SINGLE};
    const core::Molecule undrawn{std::move(undrawn_atoms), std::move(undrawn_bonds), {}, "acetate"};

    for (const auto& molecule : {acetate(-1, 0), acetate(0, -1), undrawn}) {
        const auto classification = classify(molecule, parameter_set);
        CHECK(classification.atom()[2] == 0);
        CHECK(classification.atom()[3] == 0);
        CHECK(classification.atom()[0] == 3);
        CHECK(classification.atom()[1] == 3);
    }
    const auto acid = classify(acetic_acid, parameter_set);
    CHECK(acid.atom()[2] == 3);
    CHECK(acid.atom()[3] == 3);

    const auto cation = classify(guanidinium, parameter_set);
    CHECK(cation.atom()[1] == 1);
    CHECK(cation.atom()[2] == 1);
    CHECK(cation.atom()[3] == 1);
    CHECK(cation.atom()[0] == 3);

    const auto neutral = classify(guanidine, parameter_set);
    for (std::size_t index = 0; index < 4; ++index) {
        CHECK(neutral.atom()[index] == 3);
    }

    const auto anion = classify(thiolate, parameter_set);
    CHECK(anion.atom()[1] == 2);
    CHECK(anion.atom()[0] == 3);
    CHECK(classify(ethanethiolate, parameter_set).atom()[2] == 2);
    CHECK(classify(thiol, parameter_set).atom()[1] == 3);
    CHECK(classify(thiocarbonyl, parameter_set).atom()[1] == 3);
    const auto two_sulfurs = classify(dithiolate, parameter_set);
    CHECK(two_sulfurs.atom()[1] == 3);
    CHECK(two_sulfurs.atom()[2] == 3);

    // A set made before thiolate was a group, with an empty group key in front of a plain entry:
    // the empty key matches nothing, so the ungrouped carbon and the thiolate sulfur, for which the
    // set has no entry, both select the plain entry.
    const parameters::ParameterSet older{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::atom_key(0, group, ""),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::plain_atom_key(0),
                                     .parameters = {{.name = "value", .value = 2.0}}}}}};
    const auto older_thiolate = classify(thiolate, older);
    CHECK(older_thiolate.atom()[0] == 1);
    CHECK(older_thiolate.atom()[1] == 1);

    // Group entries alone leave the atoms outside groups without a parameter.
    const parameters::ParameterSet groups_only{
        test_metadata(), {}, parameters::AtomParameters{group_entries}};
    const auto charged = acetate(0, -1);
    const auto uncovered =
        parameters::try_classify_parameters(features::TopologyFeatures{charged}, groups_only);
    REQUIRE_FALSE(uncovered);
    CHECK(uncovered.issues().size() == 5);
    CHECK(uncovered.issues()[0].location ==
          core::IssueLocation{.atom_index = 0, .atom_indices = {0}});
}

TEST_CASE("parameter classifier uses permissive bond-order fallback only when requested",
          "[parameters][classifier]") {
    const auto carbonyl = make_carbonyl();
    const parameters::ParameterSet parameter_set{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::hbo_atom_key(6, "1"),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::hbo_atom_key(8, "1"),
                                     .parameters = {{.name = "value", .value = 2.0}}}}},
        parameters::BondParameters{{{.key = chargefw::test::single_bond_key(6, 8),
                                     .parameters = {{.name = "value", .value = 3.0}}}}}};

    const auto exact =
        parameters::try_classify_parameters(features::TopologyFeatures{carbonyl}, parameter_set);
    CHECK_FALSE(exact);
    REQUIRE(exact.issues().size() == 3);
    CHECK(exact.issues()[0].kind == parameters::ClassificationIssueKind::missing_atom_parameter);
    CHECK(exact.issues()[0].location == core::IssueLocation{.atom_index = 0, .atom_indices = {0}});
    CHECK(exact.issues()[2].kind == parameters::ClassificationIssueKind::missing_bond_parameter);
    CHECK(exact.issues()[2].location == core::IssueLocation{.bond_index = 0, .bond_indices = {0}});

    const auto permissive = parameters::try_classify_parameters(
        features::TopologyFeatures{carbonyl}, parameter_set,
        {.parameter_matching = parameters::ParameterMatching::permissive});
    REQUIRE(permissive);
    const auto atom_indices = permissive.classification().atom().parameter_entry_indices();
    const auto bond_indices = permissive.classification().bond().parameter_entry_indices();
    REQUIRE(atom_indices.size() == 2);
    CHECK(atom_indices[0] == 0);
    CHECK(atom_indices[1] == 1);
    REQUIRE(bond_indices.size() == 1);
    CHECK(bond_indices[0] == 0);

    // An atom without bonds has highest bond order 0 and falls back to the single-bond entry.
    const auto lone_oxygen = make_lone_oxygen();
    const features::TopologyFeatures lone_oxygen_topology{lone_oxygen};
    CHECK_FALSE(parameters::try_classify_parameters(lone_oxygen_topology, parameter_set));
    const auto lone_permissive = parameters::try_classify_parameters(
        lone_oxygen_topology, parameter_set,
        {.parameter_matching = parameters::ParameterMatching::permissive});
    REQUIRE(lone_permissive);
    CHECK(lone_permissive.classification().atom()[0] == 1);

    // Later strict matches take precedence over earlier permissive matches.
    auto double_bond_key = chargefw::test::single_bond_key(6, 8);
    double_bond_key.bond.type = "2";
    const parameters::ParameterSet with_strict_entries{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::hbo_atom_key(6, "1"),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::hbo_atom_key(8, "1"),
                                     .parameters = {{.name = "value", .value = 2.0}}},
                                    {.key = chargefw::test::hbo_atom_key(6, "2"),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::hbo_atom_key(8, "2"),
                                     .parameters = {{.name = "value", .value = 2.0}}}}},
        parameters::BondParameters{
            {{.key = chargefw::test::single_bond_key(6, 8),
              .parameters = {{.name = "value", .value = 3.0}}},
             {.key = double_bond_key, .parameters = {{.name = "value", .value = 3.0}}}}}};
    const auto preferred = parameters::classify_parameters(
        features::TopologyFeatures{carbonyl}, with_strict_entries,
        {.parameter_matching = parameters::ParameterMatching::permissive});
    CHECK(preferred.atom()[0] == 2);
    CHECK(preferred.atom()[1] == 3);
    CHECK(preferred.bond()[0] == 1);
}

TEST_CASE("parameter classifier resolves wildcard entries in declaration order",
          "[parameters][classifier]") {
    const auto water = chargefw::test::make_water_graph();
    const parameters::ParameterSet parameter_set{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::plain_atom_key(0),
                                     .parameters = {{.name = "value", .value = 1.0}}},
                                    {.key = chargefw::test::plain_atom_key(8),
                                     .parameters = {{.name = "value", .value = 2.0}}}}}};

    const auto classification = classify(water, parameter_set);
    const auto atom_indices = classification.atom().parameter_entry_indices();
    REQUIRE(atom_indices.size() == 3);
    CHECK(atom_indices[0] == 0);
    CHECK(atom_indices[1] == 0);
    CHECK(atom_indices[2] == 0);
}

TEST_CASE("parameter classifier reports missing entries with source indices",
          "[parameters][classifier]") {
    const auto water = chargefw::test::make_water_graph();
    const parameters::ParameterSet parameter_set{
        test_metadata(),
        {},
        parameters::AtomParameters{{{.key = chargefw::test::plain_atom_key(1),
                                     .parameters = {{.name = "value", .value = 1.0}}}}}};

    const auto result =
        parameters::try_classify_parameters(features::TopologyFeatures{water}, parameter_set);
    CHECK_FALSE(result);
    REQUIRE(result.issues().size() == 1);
    CHECK(result.issues()[0].kind == parameters::ClassificationIssueKind::missing_atom_parameter);
    CHECK(result.issues()[0].location.atom_index == 0);
}

TEST_CASE("parameter classifier matches coordination bonds to coordination entries only",
          "[parameters][classifier]") {
    using Kind = parameters::AtomParameterClassificationKind;
    using BondKind = parameters::BondParameterClassificationKind;
    // A water whose oxygen coordinates a zinc ion; Zn-H is a second, unmatched coordination bond.
    const auto molecule =
        core::Molecule{{core::Atom{8, 0, "O"}, core::Atom{1, 0, "H1"}, core::Atom{1, 0, "H2"},
                        core::Atom{30, 2, "ZN"}},
                       {core::Bond{0, 1}, core::Bond{0, 2}},
                       {},
                       "hydrated zinc",
                       {core::CoordinationBond{3, 0}, core::CoordinationBond{3, 1}}};
    const auto value = [](const double number) {
        return std::vector<parameters::NamedParameter>{{.name = "value", .value = number}};
    };
    const auto bond_entry = [&](parameters::AtomParameterKey first,
                                parameters::AtomParameterKey second, const BondKind kind,
                                const double number) {
        return parameters::BondParameterEntry{.key = {.first_atom = std::move(first),
                                                      .second_atom = std::move(second),
                                                      .bond = bond_type_key(kind, "*")},
                                              .parameters = value(number)};
    };
    const auto atoms = parameters::AtomParameters{
        {{.key = chargefw::test::atom_key(1, Kind::plain, "*"), .parameters = value(1.0)},
         {.key = chargefw::test::atom_key(8, Kind::plain, "*"), .parameters = value(2.0)},
         {.key = chargefw::test::atom_key(30, Kind::plain, "*"), .parameters = value(3.0)}}};
    const auto with_entries = parameters::ParameterSet{
        test_metadata(),
        {},
        atoms,
        parameters::BondParameters{{
            // An ordinary O-Zn entry, which no coordination bond matches.
            bond_entry(chargefw::test::atom_key(8, Kind::plain, "*"),
                       chargefw::test::atom_key(30, Kind::plain, "*"), BondKind::plain, 1.0),
            bond_entry(chargefw::test::atom_key(1, Kind::plain, "*"),
                       chargefw::test::atom_key(8, Kind::plain, "*"), BondKind::plain, 2.0),
            // Endpoints in the other order; the first coordination entry that matches wins.
            bond_entry(chargefw::test::atom_key(30, Kind::plain, "*"),
                       chargefw::test::atom_key(8, Kind::bonded_elements, "HH"),
                       BondKind::coordination, 3.0),
            bond_entry(chargefw::test::atom_key(8, Kind::plain, "*"),
                       chargefw::test::atom_key(30, Kind::plain, "*"), BondKind::coordination, 4.0),
        }}};

    const auto classification = classify(molecule, with_entries);
    REQUIRE(classification.bond().size() == 2);
    CHECK(classification.bond()[0] == 1);
    CHECK(classification.bond()[1] == 1);
    REQUIRE(classification.coordination().size() == 2);
    CHECK(classification.coordination().entry(0) == std::optional<std::size_t>{2});
    CHECK_FALSE(classification.coordination().entry(1).has_value());

    // Without coordination entries, nothing is classified, and no coordination bond is missing.
    const auto without_entries = parameters::ParameterSet{
        test_metadata(),
        {},
        atoms,
        parameters::BondParameters{
            {bond_entry(chargefw::test::atom_key(1, Kind::plain, "*"),
                        chargefw::test::atom_key(8, Kind::plain, "*"), BondKind::plain, 2.0)}}};
    CHECK(classify(molecule, without_entries).coordination().empty());

    // An ordinary bond does not match a coordination entry.
    const auto bonded_zinc = core::Molecule{
        {core::Atom{8, 0, "O"}, core::Atom{30, 0, "ZN"}}, {core::Bond{0, 1}}, {}, "bonded zinc"};
    const auto only_coordination = parameters::ParameterSet{
        test_metadata(),
        {},
        atoms,
        parameters::BondParameters{{bond_entry(chargefw::test::atom_key(8, Kind::plain, "*"),
                                               chargefw::test::atom_key(30, Kind::plain, "*"),
                                               BondKind::coordination, 4.0)}}};
    const auto unmatched = parameters::try_classify_parameters(
        features::TopologyFeatures{bonded_zinc}, only_coordination);
    REQUIRE_FALSE(unmatched);
    CHECK(unmatched.issues()[0].kind ==
          parameters::ClassificationIssueKind::missing_bond_parameter);
}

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

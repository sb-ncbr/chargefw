#include "support/test_molecules.h"
#include "support/test_parameters.h"

#include <chargefw/calculation/assessment.h>
#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/molecule_collection.h>
#include <chargefw/core/position.h>
#include <chargefw/parameterization/parameter_entries.h>
#include <chargefw/parameters/models/atom_parameters.h>
#include <chargefw/parameters/models/bond_parameters.h>
#include <chargefw/parameters/models/parameter_set.h>
#include <chargefw/parameters/models/parameter_set_metadata.h>

#include <cstddef>
#include <optional>
#include <snitch/snitch.hpp>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// What the assessed molecules show about each parameter entry. The SQE sets have a plain hydrogen
// entry 0 and oxygen entry 1.

namespace calculation = chargefw::calculation;
namespace core = chargefw::core;
namespace parameterization = chargefw::parameterization;
namespace parameters = chargefw::parameters;

namespace {

auto molecule(std::vector<core::Atom> atoms, std::vector<core::Bond> bonds,
              std::vector<core::Position> positions, std::string name) -> core::Molecule {
    auto conformers = std::vector{core::Conformer{std::move(positions), "model-1"}};
    return core::Molecule{std::move(atoms), std::move(bonds), std::move(conformers),
                          std::move(name)};
}

auto hydrogen_peroxide() -> core::Molecule {
    return molecule({core::Atom{1, 0}, core::Atom{8, 0}, core::Atom{8, 0}, core::Atom{1, 0}},
                    {core::Bond{0, 1}, core::Bond{1, 2}, core::Bond{2, 3}},
                    {{.x = -0.9, .y = 0.3, .z = 0.0},
                     {.x = 0.0, .y = 0.0, .z = 0.0},
                     {.x = 1.47, .y = 0.0, .z = 0.0},
                     {.x = 2.37, .y = 0.3, .z = 0.4}},
                    "hydrogen-peroxide");
}

// O-H: both atoms have one bond.
auto hydroxyl() -> core::Molecule {
    return molecule({core::Atom{8, 0}, core::Atom{1, 0}}, {core::Bond{0, 1}},
                    {{.x = 0.0, .y = 0.0, .z = 0.0}, {.x = 0.97, .y = 0.0, .z = 0.0}}, "hydroxyl");
}

auto sqe_set(std::vector<parameters::BondParameterEntry> bonds) -> parameters::ParameterSet {
    const auto values = [](const double electronegativity) {
        return std::vector<parameters::NamedParameter>{
            {.name = "electronegativity", .value = electronegativity},
            {.name = "hardness", .value = 13.0},
            {.name = "width", .value = 1.0}};
    };
    return parameters::ParameterSet{
        parameters::ParameterSetMetadata{.id = "entries", .method_id = "sqe"},
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::plain_atom_key(1), .parameters = values(4.5)},
             {.key = chargefw::test::plain_atom_key(8), .parameters = values(8.7)}}},
        parameters::BondParameters{std::move(bonds)}};
}

auto kappa(parameters::BondParameterKey key) -> parameters::BondParameterEntry {
    return {.key = std::move(key), .parameters = {{.name = "kappa", .value = 1.0}}};
}

auto assess(std::vector<core::Molecule> molecules, parameters::ParameterSet set)
    -> calculation::AssessmentResult {
    auto result = calculation::assess(
        calculation::AssessmentRequest{.molecules = core::MoleculeCollection{std::move(molecules)},
                                       .parameter_sets = {std::move(set)},
                                       .method_id = "sqe",
                                       .parameter_set_id = "entries"});
    REQUIRE(result.default_plan() != nullptr);
    return result;
}

} // namespace

TEST_CASE("Entries report their atoms, bonds, and the bonds that follow single-bonded atoms",
          "[parameterization][parameter-entries]") {
    const auto molecules = std::vector{chargefw::test::make_water(), hydrogen_peroxide()};

    // H-O and O-O entries: every hydrogen has one bond, and only hydrogens end the H-O bonds.
    const auto separate = assess(molecules, sqe_set({kappa(chargefw::test::plain_bond_key(1, 8)),
                                                     kappa(chargefw::test::plain_bond_key(8, 8))}));
    const auto counts = parameterization::entry_counts(*separate.default_plan());
    CHECK(counts.atoms == std::vector<std::size_t>{4, 3});
    CHECK(counts.bonds == std::vector<std::size_t>{4, 1});
    using Entries = std::vector<std::optional<std::size_t>>;
    CHECK(parameterization::atom_entries(*separate.default_plan()) ==
          std::vector{Entries{1, 0, 0}, Entries{0, 1, 1, 0}});
    const auto entries = parameterization::single_bond_entries(*separate.default_plan());
    REQUIRE(entries.size() == 2);
    CHECK(entries[0].single_bonded);
    CHECK(entries[0].bond_entries == std::vector<std::size_t>{0});
    CHECK(entries[0].exclusive_bonds);
    CHECK_FALSE(entries[1].single_bonded);

    // One entry for every bond: the O-O bond has no single-bonded atom, so the entry does not
    // follow the hydrogens alone.
    const auto shared = assess(molecules, sqe_set({kappa(chargefw::test::plain_bond_key())}));
    const auto shared_entries = parameterization::single_bond_entries(*shared.default_plan());
    CHECK(shared_entries[0].single_bonded);
    CHECK(shared_entries[0].bond_entries == std::vector<std::size_t>{0});
    CHECK_FALSE(shared_entries[0].exclusive_bonds);

    // In O-H both atoms have one bond, so neither entry is single-bonded, though water's hydrogens
    // alone would be.
    const auto radical = assess({chargefw::test::make_water(), hydroxyl()},
                                sqe_set({kappa(chargefw::test::plain_bond_key(1, 8))}));
    for (const auto& entry : parameterization::single_bond_entries(*radical.default_plan())) {
        CHECK_FALSE(entry.single_bonded);
    }
    // Also for a method without bond parameters, whose classification lists no bonds.
    const auto eem_radical = calculation::assess(calculation::AssessmentRequest{
        .molecules =
            core::MoleculeCollection{std::vector{chargefw::test::make_water(), hydroxyl()}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(0.5)},
        .method_id = "eem",
        .parameter_set_id = "test-eem-ho"});
    REQUIRE(eem_radical.default_plan() != nullptr);
    for (const auto& entry : parameterization::single_bond_entries(*eem_radical.default_plan())) {
        CHECK_FALSE(entry.single_bonded);
        CHECK(entry.bond_entries.empty());
    }
}

TEST_CASE("Entries count the calculated atoms, not fixed ions",
          "[parameterization][parameter-entries]") {
    // Water (O, H, H) with a magnesium ion between its oxygen and hydrogens in atom order, held at
    // a fixed charge; the H/O set has no entry for it.
    auto atoms =
        std::vector{core::Atom{8, 0}, core::Atom{12, 2}, core::Atom{1, 0}, core::Atom{1, 0}};
    auto positions = std::vector<core::Position>{
        {0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}, {0.96, 0.0, 0.0}, {-0.24, 0.93, 0.0}};
    const auto water_with_ion = molecule(std::move(atoms), {core::Bond{0, 2}, core::Bond{0, 3}},
                                         std::move(positions), "water-with-ion");
    const auto assessment = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{water_with_ion}},
        .parameter_sets = {chargefw::test::make_eem_ho_parameters(0.5)},
        .method_id = "eem",
        .parameter_set_id = "test-eem-ho",
        .fixed_ions = calculation::FixedIons{
            .sources = {{.molecule_index = 0, .atom_index = 1, .charge = 2.0}}}});
    const auto* plan = assessment.default_plan();
    REQUIRE(plan != nullptr);

    const auto counts = parameterization::entry_counts(*plan);
    CHECK(counts.atoms == std::vector<std::size_t>{2, 1});
    CHECK(counts.bonds.empty());
    // Entries follow the molecule's atoms, with none for the ion.
    CHECK(parameterization::atom_entries(*plan) ==
          std::vector<std::vector<std::optional<std::size_t>>>{{1, std::nullopt, 0, 0}});
    // The calculated part does not line up with the molecule, so no entry is single-bonded.
    for (const auto& entry : parameterization::single_bond_entries(*plan)) {
        CHECK_FALSE(entry.single_bonded);
    }

    const auto formal = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{chargefw::test::make_water()}},
        .method_id = "formal"});
    REQUIRE(formal.default_plan() != nullptr);
    CHECK_THROWS_AS(parameterization::entry_counts(*formal.default_plan()), std::invalid_argument);
    CHECK_THROWS_AS(parameterization::single_bond_entries(*formal.default_plan()),
                    std::invalid_argument);
    CHECK_THROWS_AS(parameterization::atom_entries(*formal.default_plan()), std::invalid_argument);
}

TEST_CASE("A bond entry used in a molecule with fixed ions follows no single atom entry",
          "[parameterization][parameter-entries]") {
    // One kappa entry for every bond. In water it follows the hydrogens alone, but it is also the
    // entry of the O=O bond of an oxygen molecule calculated next to a fixed magnesium ion, whose
    // bonds are not looked at.
    auto atoms = std::vector{core::Atom{8, 0}, core::Atom{12, 2}, core::Atom{8, 0}};
    auto positions =
        std::vector<core::Position>{{0.0, 0.0, 0.0}, {5.0, 0.0, 0.0}, {1.21, 0.0, 0.0}};
    const auto oxygen_with_ion =
        molecule(std::move(atoms), {core::Bond{0, 2}}, std::move(positions), "oxygen-with-ion");
    const auto shared = sqe_set({kappa(chargefw::test::plain_bond_key())});
    const auto fixed = calculation::assess(calculation::AssessmentRequest{
        .molecules =
            core::MoleculeCollection{std::vector{chargefw::test::make_water(), oxygen_with_ion}},
        .parameter_sets = {shared},
        .method_id = "sqe",
        .parameter_set_id = "entries",
        .fixed_ions = calculation::FixedIons{
            .sources = {{.molecule_index = 1, .atom_index = 1, .charge = 2.0}}}});
    REQUIRE(fixed.default_plan() != nullptr);
    const auto entries = parameterization::single_bond_entries(*fixed.default_plan());
    CHECK(entries[0].single_bonded);
    CHECK(entries[0].bond_entries == std::vector<std::size_t>{0});
    CHECK_FALSE(entries[0].exclusive_bonds);

    // Alone, water's hydrogens have the entry to themselves.
    const auto alone = assess({chargefw::test::make_water()}, shared);
    CHECK(parameterization::single_bond_entries(*alone.default_plan())[0].exclusive_bonds);
}

TEST_CASE("Entries count matched coordination bonds as bonds",
          "[parameterization][parameter-entries]") {
    const auto values = [](const double electronegativity) {
        return std::vector<parameters::NamedParameter>{
            {.name = "electronegativity", .value = electronegativity},
            {.name = "hardness", .value = 13.0},
            {.name = "width", .value = 1.0}};
    };
    const auto coordination = [](const int first, const int second) {
        auto key = chargefw::test::plain_bond_key(first, second);
        key.bond.classification = parameters::BondParameterClassificationKind::coordination;
        return kappa(std::move(key));
    };
    // Atom entries: hydrogen 0, oxygen 1, zinc 2. Bond entries: H-O 0, O-Zn coordination 1, and
    // H-Zn coordination 2, which nothing matches.
    const auto set = parameters::ParameterSet{
        parameters::ParameterSetMetadata{.id = "entries", .method_id = "sqe"},
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::plain_atom_key(1), .parameters = values(4.5)},
             {.key = chargefw::test::plain_atom_key(8), .parameters = values(8.7)},
             {.key = chargefw::test::plain_atom_key(30), .parameters = values(3.0)}}},
        parameters::BondParameters{{kappa(chargefw::test::plain_bond_key(1, 8)),
                                    coordination(8, 30), coordination(1, 30)}}};
    const auto with_links = [](std::vector<core::Atom> atoms, std::vector<core::Bond> bonds,
                               std::vector<core::Position> positions,
                               std::vector<core::CoordinationBond> links) {
        return core::Molecule{std::move(atoms), std::move(bonds),
                              std::vector{core::Conformer{std::move(positions), "model-1"}}, "zinc",
                              std::move(links)};
    };

    // Zinc between two hydroxides: each oxygen has a bond and a coordination bond, the zinc two
    // coordination bonds, so only the hydrogens have a single bond.
    const auto two =
        assess({with_links({core::Atom{30, 2}, core::Atom{8, -1}, core::Atom{1, 0},
                            core::Atom{8, -1}, core::Atom{1, 0}},
                           {core::Bond{1, 2}, core::Bond{3, 4}},
                           {{.x = 0.0}, {.x = 2.0}, {.x = 2.9}, {.x = -2.0}, {.x = -2.9}},
                           {core::CoordinationBond{0, 1}, core::CoordinationBond{0, 3}})},
               set);
    const auto counts = parameterization::entry_counts(*two.default_plan());
    CHECK(counts.atoms == std::vector<std::size_t>{2, 2, 1});
    CHECK(counts.bonds == std::vector<std::size_t>{2, 2, 0});
    const auto entries = parameterization::single_bond_entries(*two.default_plan());
    REQUIRE(entries.size() == 3);
    CHECK(entries[0].single_bonded);
    CHECK(entries[0].bond_entries == std::vector<std::size_t>{0});
    CHECK(entries[0].exclusive_bonds);
    CHECK_FALSE(entries[1].single_bonded);
    CHECK_FALSE(entries[2].single_bonded);

    // Zinc with one hydroxide: the zinc has a single link, its coordination bond.
    const auto one = assess(
        {with_links({core::Atom{30, 1}, core::Atom{8, -1}, core::Atom{1, 0}}, {core::Bond{1, 2}},
                    {{.x = 0.0}, {.x = 2.0}, {.x = 2.9}}, {core::CoordinationBond{0, 1}})},
        set);
    const auto one_entries = parameterization::single_bond_entries(*one.default_plan());
    CHECK(one_entries[0].single_bonded);
    CHECK_FALSE(one_entries[1].single_bonded);
    CHECK(one_entries[2].single_bonded);
    CHECK(one_entries[2].bond_entries == std::vector<std::size_t>{1});
    CHECK(one_entries[2].exclusive_bonds);

    // The same holds for coordination entries used in a molecule with fixed ions. Two waters
    // joined by a coordination bond, next to a fixed magnesium ion, use the O-Zn entry's place when
    // it is an entry for every coordination bond; the zinc's coordination bond no longer has it to
    // itself.
    const auto broad = parameters::ParameterSet{
        parameters::ParameterSetMetadata{.id = "entries", .method_id = "sqe"},
        {},
        set.atom(),
        parameters::BondParameters{
            {kappa(chargefw::test::plain_bond_key(1, 8)), [] {
                 auto key = chargefw::test::plain_bond_key();
                 key.bond.classification =
                     parameters::BondParameterClassificationKind::coordination;
                 return kappa(std::move(key));
             }()}}};
    const auto zinc_hydroxide =
        with_links({core::Atom{30, 1}, core::Atom{8, -1}, core::Atom{1, 0}}, {core::Bond{1, 2}},
                   {{.x = 0.0}, {.x = 2.0}, {.x = 2.9}}, {core::CoordinationBond{0, 1}});
    const auto waters_with_ion =
        with_links({core::Atom{8, 0}, core::Atom{1, 0}, core::Atom{1, 0}, core::Atom{12, 2},
                    core::Atom{8, 0}, core::Atom{1, 0}, core::Atom{1, 0}},
                   {core::Bond{0, 1}, core::Bond{0, 2}, core::Bond{4, 5}, core::Bond{4, 6}},
                   {{.x = 0.0},
                    {.x = 0.96},
                    {.x = -0.24, .y = 0.93},
                    {.x = 9.0},
                    {.x = 0.0, .z = 3.0},
                    {.x = 0.96, .z = 3.0},
                    {.x = -0.24, .y = 0.93, .z = 3.0}},
                   {core::CoordinationBond{0, 5}});
    const auto zinc_alone = assess({zinc_hydroxide}, broad);
    CHECK(parameterization::single_bond_entries(*zinc_alone.default_plan())[2].exclusive_bonds);
    const auto with_fixed = calculation::assess(calculation::AssessmentRequest{
        .molecules = core::MoleculeCollection{std::vector{zinc_hydroxide, waters_with_ion}},
        .parameter_sets = {broad},
        .method_id = "sqe",
        .parameter_set_id = "entries",
        .fixed_ions = calculation::FixedIons{
            .sources = {{.molecule_index = 1, .atom_index = 3, .charge = 2.0}}}});
    REQUIRE(with_fixed.default_plan() != nullptr);
    const auto fixed_entries = parameterization::single_bond_entries(*with_fixed.default_plan());
    CHECK(fixed_entries[2].single_bonded);
    CHECK(fixed_entries[2].bond_entries == std::vector<std::size_t>{1});
    CHECK_FALSE(fixed_entries[2].exclusive_bonds);
}

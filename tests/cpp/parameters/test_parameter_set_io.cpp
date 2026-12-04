#include "support/test_exceptions.h"
#include "support/test_parameters.h"

#include <chargefw/methods/method_registry.h>
#include <chargefw/parameterization/parameter_vector.h>
#include <chargefw/parameters/io/parameter_set_io.h>
#include <chargefw/parameters/io/parse_error.h>
#include <chargefw/parameters/models/atom_parameters.h>
#include <chargefw/parameters/models/bond_parameters.h>
#include <chargefw/parameters/models/common_parameters.h>
#include <chargefw/parameters/models/parameter_set.h>

#include <algorithm>
#include <array>
#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <vector>

#include <snitch/snitch.hpp>

namespace parameterization = chargefw::parameterization;
namespace parameters = chargefw::parameters;

namespace {

#ifndef CHARGEFW_TEST_PARAMETER_DIR
#error "CHARGEFW_TEST_PARAMETER_DIR must be defined"
#endif

auto peoe_file() -> std::filesystem::path {
    return std::filesystem::path{CHARGEFW_TEST_PARAMETER_DIR} / "PEOE_original.json";
}

auto bad_length_json() -> std::string_view {
    return R"json(
{
  "metadata": {
    "id": "bad",
    "name": "Bad",
    "method": "peoe"
  },
  "atom": {
    "names": ["A", "B", "C"],
    "data": [
      {
        "key": {"element": "H", "classifier": "hbo", "type": "1"},
        "values": [7.17, 6.24]
      }
    ]
  }
}
)json";
}

auto missing_id_json() -> std::string_view {
    return R"json(
{
  "metadata": {
    "name": "No ID",
    "method": "peoe"
  }
}
)json";
}

auto named_bond_key_json() -> std::string_view {
    return R"json(
{
  "metadata": {
    "id": "named-bond",
    "name": "Named bond",
    "method": "sqeqp"
  },
  "bond": {
    "names": ["kappa"],
    "data": [
      {
        "key": {
          "atoms": [
            {"element": "C", "classifier": "bonded", "type": "CNO"},
            {"element": "C", "classifier": "bonded", "type": "CCN"}
          ],
          "bond": {"classifier": "bo", "type": "1"}
        },
        "values": [1.0]
      }
    ]
  }
}
)json";
}

auto unknown_element_json() -> std::string_view {
    return R"json(
{
  "metadata": {
    "id": "bad",
    "name": "Bad",
    "method": "peoe"
  },
  "atom": {
    "names": ["A"],
    "data": [
      {
        "key": {"element": "Xx", "classifier": "hbo", "type": "1"},
        "values": [1.0]
      }
    ]
  }
}
)json";
}

auto unknown_classification_json() -> std::string_view {
    return R"json(
{
  "metadata": {
    "id": "bad",
    "name": "Bad",
    "method": "peoe"
  },
  "atom": {
    "names": ["A"],
    "data": [
      {
        "key": {"element": "H", "classifier": "unknown", "type": "1"},
        "values": [1.0]
      }
    ]
  }
}
)json";
}

} // namespace

TEST_CASE("parameter set loads from a PEOE JSON file", "[parameters][io]") {
    const auto parameter_set = parameters::load_parameter_set_json_file(peoe_file());

    CHECK(parameter_set.id() == std::string_view{"PEOE_original"});
    CHECK(parameter_set.method_id() == std::string_view{"peoe"});

    CHECK(parameter_set.common().size() == 1);
    CHECK(parameter_set.common().contains("dampH"));
    CHECK(parameter_set.common().parameter("dampH") == 20.02);

    REQUIRE_FALSE(parameter_set.atom().empty());

    const auto& hydrogen = parameter_set.atom()[0];

    CHECK(hydrogen.key.atomic_number == 1);
    CHECK(hydrogen.key.classification ==
          parameters::AtomParameterClassificationKind::highest_bond_order);
    CHECK(hydrogen.key.type == "1");

    CHECK(parameter_set.atom().contains(0, "A"));
    CHECK(parameter_set.atom().contains(0, "B"));
    CHECK(parameter_set.atom().contains(0, "C"));

    CHECK(parameter_set.atom().parameter(0, "A") == 7.17);
    CHECK(parameter_set.atom().parameter(0, "B") == 6.24);
    CHECK(parameter_set.atom().parameter(0, "C") == -0.56);
}

TEST_CASE("parameter sets load grouped by method in selection order", "[parameters][io]") {
    const auto parameter_sets =
        parameters::load_parameter_sets_json_directory(CHARGEFW_TEST_PARAMETER_DIR);
    for (std::size_t index = 1; index < parameter_sets.size(); ++index) {
        const auto& previous = parameter_sets[index - 1];
        const auto& current = parameter_sets[index];
        CAPTURE(previous.id(), current.id());
        CHECK(previous.method_id() <= current.method_id());
        if (previous.method_id() == current.method_id()) {
            CHECK(previous.priority() >= current.priority());
            if (previous.priority() == current.priority()) {
                CHECK(previous.id() < current.id());
            }
        }
    }
}

TEST_CASE("bundled parameter sets identify registered methods and satisfy their requirements",
          "[parameters][io]") {
    const auto parameter_sets =
        parameters::load_parameter_sets_json_directory(CHARGEFW_TEST_PARAMETER_DIR);
    REQUIRE_FALSE(parameter_sets.empty());
    const auto& registry = chargefw::methods::method_registry();
    auto ids = std::unordered_set<std::string>{};

    for (const auto& parameter_set : parameter_sets) {
        CAPTURE(parameter_set.id());
        CHECK_FALSE(parameter_set.id().empty());
        CHECK(ids.insert(std::string{parameter_set.id()}).second);

        const auto* method = registry.find(parameter_set.method_id());
        REQUIRE(method != nullptr);
        const auto requirements = method->requirements();
        const auto used = [](const auto& names, const std::string_view name) {
            return std::ranges::find(names, name) != names.end();
        };
        for (const auto& parameter : parameter_set.common().parameters()) {
            CHECK(used(requirements.common_parameters, parameter.name));
        }
        for (const auto& entry : parameter_set.atom().entries()) {
            for (const auto& parameter : entry.parameters) {
                CHECK(used(requirements.atom_parameters, parameter.name));
            }
        }
        for (const auto& entry : parameter_set.bond().entries()) {
            for (const auto& parameter : entry.parameters) {
                CHECK(used(requirements.bond_parameters, parameter.name));
            }
        }

        for (const auto name : requirements.common_parameters) {
            CHECK(parameter_set.common().contains(name));
        }

        if (!requirements.atom_parameters.empty()) {
            REQUIRE_FALSE(parameter_set.atom().empty());
        }
        for (std::size_t entry_index = 0; entry_index < parameter_set.atom().size();
             ++entry_index) {
            for (const auto name : requirements.atom_parameters) {
                CHECK(parameter_set.atom().contains(entry_index, name));
            }
        }

        if (!requirements.bond_parameters.empty()) {
            REQUIRE_FALSE(parameter_set.bond().empty());
        }
        for (std::size_t entry_index = 0; entry_index < parameter_set.bond().size();
             ++entry_index) {
            for (const auto name : requirements.bond_parameters) {
                CHECK(parameter_set.bond().contains(entry_index, name));
            }
        }
    }
}

TEST_CASE("parameter set rejects malformed JSON", "[parameters][io]") {
    const auto load_missing_id = [] {
        std::istringstream input{std::string{missing_id_json()}};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    CHECK_THROWS_AS(load_missing_id(), parameters::ParseError);

    const auto load_bad_length = [] {
        std::istringstream input{std::string{bad_length_json()}};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    CHECK_THROWS_AS(load_bad_length(), parameters::ParseError);

    const auto load_unknown_element = [] {
        std::istringstream input{std::string{unknown_element_json()}};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    CHECK_THROWS_AS(load_unknown_element(), parameters::ParseError);

    const auto load_unknown_classification = [] {
        std::istringstream input{std::string{unknown_classification_json()}};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    CHECK_THROWS_MATCHES(load_unknown_classification(), parameters::ParseError,
                         snitch::matchers::with_what_contains{"atom.data[0].key.classifier"});

    const auto load_section = [](const std::string_view section) {
        std::istringstream input{
            R"({"metadata": {"id": "bad", "name": "Bad", "method": "peoe"}, )" +
            std::string{section} + "}"};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    CHECK_THROWS_MATCHES(
        load_section(R"("atom": {"names": ["A"], "data": [{"key": )"
                     R"({"element": "H", "classifier": "plain", "type": "1"}, "values": [1.0]}]})"),
        parameters::ParseError, snitch::matchers::with_what_contains{"atom.data[0].key.type"});
    CHECK_THROWS_MATCHES(
        load_section(R"("bond": {"names": ["B"], "data": [{"key": {"atoms": [)"
                     R"({"element": "H", "classifier": "plain", "type": "*"}, )"
                     R"({"element": "H", "classifier": "plain", "type": "*"}], )"
                     R"("bond": {"classifier": "plain", "type": "1"}}, "values": [1.0]}]})"),
        parameters::ParseError, snitch::matchers::with_what_contains{"bond.data[0].key.bond.type"});
    CHECK_THROWS_MATCHES(
        load_section(R"("bond": {"names": ["B"], "data": [{"key": {"atoms": [)"
                     R"({"element": "O", "classifier": "plain", "type": "*"}, )"
                     R"({"element": "Zn", "classifier": "plain", "type": "*"}], )"
                     R"("bond": {"classifier": "coordination", "type": "1"}}, "values": [1.0]}]})"),
        parameters::ParseError, snitch::matchers::with_what_contains{"bond.data[0].key.bond.type"});
    // A group key names a group, also as the atom of a bond key.
    CHECK_THROWS_MATCHES(
        load_section(R"("atom": {"names": ["A"], "data": [{"key": )"
                     R"({"element": "O", "classifier": "group", "type": ""}, "values": [1.0]}]})"),
        parameters::ParseError, snitch::matchers::with_what_contains{"atom.data[0].key.type"});
    CHECK_THROWS_MATCHES(
        load_section(R"("bond": {"names": ["B"], "data": [{"key": {"atoms": [)"
                     R"({"element": "C", "classifier": "plain", "type": "*"}, )"
                     R"({"element": "O", "classifier": "group", "type": ""}], )"
                     R"("bond": {"classifier": "plain", "type": "*"}}, "values": [1.0]}]})"),
        parameters::ParseError,
        snitch::matchers::with_what_contains{"bond.data[0].key.atoms[1].type"});
}

TEST_CASE("parameter set rejects content this version does not read", "[parameters][io]") {
    const auto load = [](const std::string_view metadata, const std::string_view rest) {
        std::istringstream input{R"({"metadata": {"id": "test", "method": "eem")" +
                                 std::string{metadata} + "}" + std::string{rest} + "}"};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };
    const auto atom = [](const std::string_view key_extra, const std::string_view entry_extra) {
        return R"(, "atom": {"names": ["A"], "data": [{"key": {"element": "H", )"
               R"("classifier": "plain", "type": "*")" +
               std::string{key_extra} + R"(}, "values": [1.0])" + std::string{entry_extra} + "}]}";
    };

    // One unknown member at each level, and a later format version.
    const auto rejected = std::array{
        std::pair{std::string{}, std::string{R"(, "solvent": {})"}},
        std::pair{std::string{},
                  std::string{R"(, "common": {"names": [], "values": [], "unit": "eV"})"}},
        std::pair{std::string{}, atom(R"(, "charge": 1)", "")},
        std::pair{std::string{}, atom("", R"(, "weight": 2)")},
        std::pair{std::string{R"(, "format_version": 2)"}, std::string{}},
    };
    for (const auto& [metadata, rest] : rejected) {
        CAPTURE(metadata, rest);
        CHECK_THROWS_AS(load(metadata, rest), parameters::ParseError);
    }

    // The kind is which format the reader reads, not which check comes first. A file of another
    // version is unsupported whatever else it has, here a member that version 1 lacks and no ID.
    const auto refusal = [](const std::string& text, std::string source_name = {}) {
        std::istringstream input{text};
        const auto error = chargefw::test::thrown<parameters::ParseError>([&] {
            static_cast<void>(parameters::load_parameter_set_json(input, std::move(source_name)));
        });
        REQUIRE(error.has_value());
        return *error;
    };
    const auto later =
        refusal(R"({"metadata": {"format_version": 2, "method": "eem"}, "units": {}})");
    CHECK(later.kind() == parameters::ParseErrorKind::unsupported);
    CHECK(refusal(R"({"metadata": {"format_version": "2", "id": "x", "method": "eem"}})").kind() ==
          parameters::ParseErrorKind::malformed);

    // The source is named once, in what() and not in the reason.
    const std::string wrong_type{R"({"metadata": {"id": 7, "method": "eem"}})"};
    const auto unnamed = refusal(wrong_type);
    const auto named = refusal(wrong_type, "my_set.json");
    CHECK(named.kind() == parameters::ParseErrorKind::malformed);
    CHECK(named.reason() == unnamed.reason());
    CHECK(named.reason().starts_with("metadata.id: "));
    CHECK(named.source_name() == "my_set.json");
    CHECK(std::string_view{named.what()} == "my_set.json: " + named.reason());
    CHECK(std::string_view{unnamed.what()} == unnamed.reason());

    // An empty stream is refused for its content; a stream that failed is not. The reason for
    // text that is not JSON says where, without the code of the JSON library.
    CHECK(refusal("").kind() == parameters::ParseErrorKind::malformed);
    const auto not_json = refusal(R"({"metadata": )");
    CHECK(not_json.reason().starts_with("invalid JSON: "));
    CHECK(not_json.reason().contains("line 1"));
    CHECK_FALSE(not_json.reason().contains("json.exception"));
    for (const auto state : {std::ios::failbit, std::ios::badbit}) {
        std::istringstream input{wrong_type};
        input.setstate(state);
        auto refused = false;
        auto failed = false;
        try {
            static_cast<void>(parameters::load_parameter_set_json(input));
        } catch (const parameters::ParseError&) {
            refused = true;
        } catch (const std::runtime_error&) {
            failed = true;
        }
        CHECK(failed);
        CHECK_FALSE(refused);
    }
    CHECK_THROWS_MATCHES(load("", atom(R"(, "charge": 1)", "")), parameters::ParseError,
                         snitch::matchers::with_what_contains{"atom.data[0].key"});

    // Metadata may hold other members; format version 1 is the default.
    CHECK_NOTHROW(load(R"(, "format_version": 1, "source": "protein")", atom("", "")));
}

TEST_CASE("parameter set rejects priorities outside uint16 range", "[parameters][io]") {
    const auto load = [](const std::string_view priority) {
        std::istringstream input{"{\"metadata\":{\"id\":\"test\",\"name\":\"Test\","
                                 "\"method\":\"peoe\",\"priority\":" +
                                 std::string{priority} + "}}"};
        static_cast<void>(parameters::load_parameter_set_json(input));
    };

    CHECK_THROWS_AS(load("-1"), parameters::ParseError);
    CHECK_THROWS_AS(load("65536"), parameters::ParseError);
    CHECK_THROWS_AS(load("4294967297"), parameters::ParseError);
    CHECK_NOTHROW(load("0"));
    CHECK_NOTHROW(load("65535"));
}

TEST_CASE("parameter set loads named unordered bond keys", "[parameters][io]") {
    std::istringstream input{std::string{named_bond_key_json()}};
    const auto parameter_set = parameters::load_parameter_set_json(input);

    REQUIRE(parameter_set.bond().size() == 1);
    CHECK(parameter_set.bond().parameter(0, "kappa") == 1.0);
}

TEST_CASE("parameter set loads and saves degree atom keys", "[parameters][io]") {
    std::istringstream input{std::string{R"json(
{
  "metadata": {"id": "degree", "name": "Degree", "method": "sqeqp"},
  "bond": {
    "names": ["kappa"],
    "data": [
      {
        "key": {
          "atoms": [
            {"element": "C", "classifier": "degree", "type": "3"},
            {"element": "O", "classifier": "degree", "type": "1"}
          ],
          "bond": {"classifier": "plain", "type": "*"}
        },
        "values": [1.0]
      }
    ]
  }
}
)json"}};
    const auto parameter_set = parameters::load_parameter_set_json(input);

    REQUIRE(parameter_set.bond().size() == 1);
    const auto& key = parameter_set.bond()[0].key;
    CHECK(key.first_atom.classification ==
          parameters::AtomParameterClassificationKind::bonded_count);
    CHECK(key.first_atom.type == "3");

    std::stringstream output;
    parameters::save_parameter_set_json(parameter_set, output);
    const auto reloaded = parameters::load_parameter_set_json(output);
    REQUIRE(reloaded.bond().size() == 1);
    const auto& saved = reloaded.bond()[0].key;
    CHECK(saved.first_atom.classification ==
          parameters::AtomParameterClassificationKind::bonded_count);
    CHECK(saved.first_atom.type == "3");
    CHECK(saved.second_atom.classification ==
          parameters::AtomParameterClassificationKind::bonded_count);
    CHECK(saved.second_atom.type == "1");
}

namespace {

auto round_trip(const parameters::ParameterSet& set) -> parameters::ParameterSet {
    std::stringstream stream;
    parameters::save_parameter_set_json(set, stream);
    return parameters::load_parameter_set_json(stream);
}

auto check_equal_sets(const parameters::ParameterSet& expected,
                      const parameters::ParameterSet& actual) -> void {
    CHECK(actual.id() == expected.id());
    CHECK(actual.method_id() == expected.method_id());
    CHECK(actual.name() == expected.name());
    CHECK(actual.metadata().publication == expected.metadata().publication);
    CHECK(actual.metadata().notes == expected.metadata().notes);
    CHECK(actual.priority() == expected.priority());
    CHECK(parameters::compatible(expected, actual));
    CHECK(parameterization::parameter_values(actual) ==
          parameterization::parameter_values(expected));
}

} // namespace

TEST_CASE("bundled parameter sets read back equal after writing", "[parameters][io]") {
    const auto parameter_sets =
        parameters::load_parameter_sets_json_directory(CHARGEFW_TEST_PARAMETER_DIR);
    REQUIRE_FALSE(parameter_sets.empty());

    for (const auto& parameter_set : parameter_sets) {
        CAPTURE(parameter_set.id());
        check_equal_sets(parameter_set, round_trip(parameter_set));
    }
}

TEST_CASE("parameter set with wildcard keys and priority reads back equal after writing",
          "[parameters][io]") {
    const auto set = parameters::ParameterSet{
        {.id = "written", .method_id = "test", .notes = "Line one\nline \"two\"", .priority = 7},
        parameters::CommonParameters{{{.name = "kappa", .value = 0.1}}},
        parameters::AtomParameters{{{.key = chargefw::test::plain_atom_key(0),
                                     .parameters = {{.name = "A", .value = 1.0 / 3.0}}}}},
        parameters::BondParameters{{{.key = chargefw::test::plain_bond_key(),
                                     .parameters = {{.name = "kappa", .value = -2.5e-7}}}}}};

    check_equal_sets(set, round_trip(set));
}

TEST_CASE("parameter set round trip keeps coordination bond entries", "[parameters][io]") {
    auto coordination = chargefw::test::plain_bond_key(8, 30);
    coordination.bond.classification = parameters::BondParameterClassificationKind::coordination;
    const auto set = parameters::ParameterSet{
        {.id = "coordinated", .method_id = "test"},
        {},
        parameters::AtomParameters{{{.key = chargefw::test::plain_atom_key(0),
                                     .parameters = {{.name = "A", .value = 1.0}}}}},
        parameters::BondParameters{
            {{.key = chargefw::test::plain_bond_key(),
              .parameters = {{.name = "kappa", .value = 2.0}}},
             {.key = coordination, .parameters = {{.name = "kappa", .value = 3.0}}}}}};

    const auto loaded = round_trip(set);
    check_equal_sets(set, loaded);
    CHECK(loaded.bond().entries()[1].key.bond.classification ==
          parameters::BondParameterClassificationKind::coordination);
}

TEST_CASE("parameter set round trip keeps group names, also ones this version does not know",
          "[parameters][io]") {
    using Kind = parameters::AtomParameterClassificationKind;
    const auto set = parameters::ParameterSet{
        {.id = "groups", .method_id = "test"},
        {},
        parameters::AtomParameters{
            {{.key = chargefw::test::atom_key(8, Kind::ionizable_group, "carboxylate"),
              .parameters = {{.name = "A", .value = 1.0}}},
             {.key = chargefw::test::atom_key(8, Kind::ionizable_group, "sulfonate"),
              .parameters = {{.name = "A", .value = 2.0}}},
             {.key = chargefw::test::plain_atom_key(0),
              .parameters = {{.name = "A", .value = 3.0}}}}}};

    const auto loaded = round_trip(set);
    check_equal_sets(set, loaded);
    CHECK(loaded.atom().entries()[1].key.type == "sulfonate");
}

TEST_CASE("parameter sets that the JSON format cannot represent are not written",
          "[parameters][io]") {
    using AtomEntries = std::vector<parameters::AtomParameterEntry>;
    using BondEntries = std::vector<parameters::BondParameterEntry>;
    const auto value = std::vector<parameters::NamedParameter>{{.name = "A", .value = 1.0}};

    auto plain_typed_atom = chargefw::test::plain_atom_key(6);
    plain_typed_atom.type = "1";
    auto plain_typed_bond = chargefw::test::plain_bond_key(1, 8);
    plain_typed_bond.bond.type = "2";
    auto bond_with_plain_typed_atom = chargefw::test::plain_bond_key(1, 8);
    bond_with_plain_typed_atom.second_atom = plain_typed_atom;
    auto unknown_element = chargefw::test::plain_atom_key(200);
    const auto unnamed_group = chargefw::test::atom_key(
        8, parameters::AtomParameterClassificationKind::ionizable_group, "");
    auto bond_with_unnamed_group = chargefw::test::plain_bond_key(6, 8);
    bond_with_unnamed_group.second_atom = unnamed_group;
    auto typed_coordination = chargefw::test::plain_bond_key(8, 30);
    typed_coordination.bond.classification =
        parameters::BondParameterClassificationKind::coordination;
    typed_coordination.bond.type = "1";

    const auto cases = std::vector<std::pair<std::string, std::pair<AtomEntries, BondEntries>>>{
        {"entries with different names",
         {{{.key = chargefw::test::plain_atom_key(1), .parameters = value},
           {.key = chargefw::test::plain_atom_key(8), .parameters = {{.name = "B", .value = 2.0}}}},
          {}}},
        {"plain atom key with a type", {{{.key = plain_typed_atom, .parameters = value}}, {}}},
        {"plain bond key with a type", {{}, {{.key = plain_typed_bond, .parameters = value}}}},
        {"coordination bond key with a type",
         {{}, {{.key = typed_coordination, .parameters = value}}}},
        {"bond key with an invalid atom key",
         {{}, {{.key = bond_with_plain_typed_atom, .parameters = value}}}},
        {"unknown element", {{{.key = unknown_element, .parameters = value}}, {}}},
        {"group atom key without a group name",
         {{{.key = unnamed_group, .parameters = value}}, {}}},
        {"bond key with a group atom key without a group name",
         {{}, {{.key = bond_with_unnamed_group, .parameters = value}}}}};

    for (const auto& [label, entries] : cases) {
        CAPTURE(label);
        const auto set = parameters::ParameterSet{{.id = "unwritable", .method_id = "test"},
                                                  {},
                                                  parameters::AtomParameters{entries.first},
                                                  parameters::BondParameters{entries.second}};
        std::stringstream stream;
        CHECK_THROWS_AS(parameters::save_parameter_set_json(set, stream), std::invalid_argument);
        CHECK(stream.str().empty());
    }
}

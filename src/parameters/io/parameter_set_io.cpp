#include <chargefw/core/periodic_table.h>
#include <chargefw/parameters/io/parameter_data_paths.h>
#include <chargefw/parameters/io/parameter_set_io.h>

#include <chargefw/parameters/io/parse_error.h>

#include "parameters/parameter_helpers.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <istream>
#include <limits>
#include <memory>
#include <ostream>
#include <print>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace chargefw::parameters {
namespace {

using Json = nlohmann::json;

[[nodiscard]] auto json_type_name(const Json& value) -> std::string {
    return std::string{value.type_name()};
}

[[noreturn]] auto throw_error(const std::string& context, const std::string& message) -> void {
    throw ParseError{ParseErrorKind::malformed,
                     context.empty() ? message : context + ": " + message};
}

[[nodiscard]] auto child_context(const std::string& context, const std::string_view child)
    -> std::string {
    if (context.empty()) {
        return std::string{child};
    }

    return context + "." + std::string{child};
}

[[nodiscard]] auto array_context(const std::string& context, const std::size_t index)
    -> std::string {
    return context + "[" + std::to_string(index) + "]";
}

auto ensure_object(const Json& value, const std::string& context) -> void {
    if (!value.is_object()) {
        throw_error(context, "expected object, got " + json_type_name(value));
    }
}

// Content this version does not know is an error, not ignored: a file from a later version could
// otherwise give charges without the content it added. Only metadata may hold other members.
auto ensure_known_members(const Json& object, const std::initializer_list<std::string_view> known,
                          const std::string& context) -> void {
    for (const auto& item : object.items()) {
        if (std::ranges::find(known, item.key()) == known.end()) {
            throw_error(context, "unknown member '" + item.key() + "'");
        }
    }
}

auto ensure_array(const Json& value, const std::string& context) -> void {
    if (!value.is_array()) {
        throw_error(context, "expected array, got " + json_type_name(value));
    }
}

[[nodiscard]] auto required_member(const Json& object, const std::string_view name,
                                   const std::string& context) -> const Json& {
    ensure_object(object, context);

    const auto found = object.find(std::string{name});

    if (found == object.end()) {
        throw_error(context, "missing required member '" + std::string{name} + "'");
    }

    return *found;
}

[[nodiscard]] auto optional_member(const Json& object, const std::string_view name) -> const Json* {
    if (!object.is_object()) {
        return nullptr;
    }

    const auto found = object.find(std::string{name});

    if (found == object.end()) {
        return nullptr;
    }

    return std::addressof(*found);
}

[[nodiscard]] auto require_string(const Json& value, const std::string& context) -> std::string {
    if (!value.is_string()) {
        throw_error(context, "expected string, got " + json_type_name(value));
    }

    return value.get<std::string>();
}

[[nodiscard]] auto require_double(const Json& value, const std::string& context) -> double {
    if (!value.is_number()) {
        throw_error(context, "expected number, got " + json_type_name(value));
    }

    const auto number = value.get<double>();

    if (!std::isfinite(number)) {
        throw_error(context, "expected finite number");
    }

    return number;
}

[[nodiscard]] auto require_uint16(const Json& value, const std::string& context) -> std::uint16_t {
    if (!value.is_number_integer()) {
        throw_error(context, "expected integer, got " + json_type_name(value));
    }

    if (value.is_number_unsigned()) {
        const auto number = value.get<std::uint64_t>();
        if (number > std::numeric_limits<std::uint16_t>::max()) {
            throw_error(context, "expected integer in range [0, 65535]");
        }
        return static_cast<std::uint16_t>(number);
    }

    const auto number = value.get<std::int64_t>();
    if (!std::in_range<std::uint16_t>(number)) {
        throw_error(context, "expected integer in range [0, 65535]");
    }

    return static_cast<std::uint16_t>(number);
}

[[nodiscard]] auto optional_string_member(const Json& object, const std::string_view name,
                                          const std::string& context) -> std::string {
    const auto* value = optional_member(object, name);

    if (value == nullptr) {
        return {};
    }

    return require_string(*value, child_context(context, name));
}

[[nodiscard]] auto parse_metadata(const Json& root, const std::string& context)
    -> ParameterSetMetadata {
    const auto metadata_context = child_context(context, "metadata");
    const auto& metadata_json = required_member(root, "metadata", context);

    ensure_object(metadata_json, metadata_context);

    auto metadata = ParameterSetMetadata{};

    metadata.id = require_string(required_member(metadata_json, "id", metadata_context),
                                 child_context(metadata_context, "id"));

    if (metadata.id.empty()) {
        throw_error(child_context(metadata_context, "id"), "must not be empty");
    }

    metadata.method_id = require_string(required_member(metadata_json, "method", metadata_context),
                                        child_context(metadata_context, "method"));

    if (metadata.method_id.empty()) {
        throw_error(child_context(metadata_context, "method"), "must not be empty");
    }

    metadata.name = optional_string_member(metadata_json, "name", metadata_context);
    metadata.publication = optional_string_member(metadata_json, "publication", metadata_context);
    metadata.notes = optional_string_member(metadata_json, "notes", metadata_context);

    if (const auto* priority = optional_member(metadata_json, "priority")) {
        metadata.priority = require_uint16(*priority, child_context(metadata_context, "priority"));
    }

    return metadata;
}

[[nodiscard]] auto parse_names(const Json& object, const std::string& context)
    -> std::vector<std::string> {
    const auto names_context = child_context(context, "names");
    const auto& names_json = required_member(object, "names", context);

    ensure_array(names_json, names_context);

    std::vector<std::string> names;
    names.reserve(names_json.size());

    for (std::size_t index = 0; index < names_json.size(); ++index) {
        auto name = require_string(names_json[index], array_context(names_context, index));
        if (std::ranges::find(names, name) != names.end()) {
            throw_error(array_context(names_context, index), "duplicate name '" + name + "'");
        }
        names.push_back(std::move(name));
    }

    return names;
}

[[nodiscard]] auto make_named_parameters(const std::vector<std::string>& names,
                                         const Json& values_json, const std::string& context)
    -> std::vector<NamedParameter> {
    ensure_array(values_json, context);

    if (values_json.size() != names.size()) {
        throw_error(context, "value count " + std::to_string(values_json.size()) +
                                 " does not match name count " + std::to_string(names.size()));
    }

    std::vector<NamedParameter> parameters;
    parameters.reserve(names.size());

    for (std::size_t index = 0; index < names.size(); ++index) {
        parameters.push_back(NamedParameter{
            .name = names[index],
            .value = require_double(values_json[index], array_context(context, index))});
    }

    return parameters;
}

[[nodiscard]] auto parse_common_parameters(const Json& root, const std::string& context)
    -> CommonParameters {
    const auto* common_json = optional_member(root, "common");

    if (common_json == nullptr) {
        return CommonParameters{};
    }

    const auto common_context = child_context(context, "common");
    ensure_object(*common_json, common_context);
    ensure_known_members(*common_json, {"names", "values"}, common_context);

    const auto names = parse_names(*common_json, common_context);

    const auto values_context = child_context(common_context, "values");
    const auto& values_json = required_member(*common_json, "values", common_context);

    return CommonParameters{make_named_parameters(names, values_json, values_context)};
}

[[nodiscard]] auto require_named_string(const Json& object, const std::string_view name,
                                        const std::string& context) -> std::string {
    const auto field_context = child_context(context, name);
    return require_string(required_member(object, name, context), field_context);
}

[[nodiscard]] auto atomic_number_from_symbol(const std::string& symbol, const std::string& context)
    -> int {
    if (symbol == "*") {
        return 0;
    }

    try {
        return core::periodic_table().element(symbol).atomic_number;
    } catch (const std::out_of_range&) {
        throw_error(context, "unknown element symbol '" + symbol + "'");
    }
}

// Converts a classifier name, reporting an unknown name at its JSON location.
template <typename Convert>
[[nodiscard]] auto classifier_kind(const Convert& convert, const std::string& classifier,
                                   const std::string& context) {
    try {
        return convert(classifier);
    } catch (const std::invalid_argument& error) {
        throw_error(context, error.what());
    }
}

// A plain classifier always derives type "*", so any other type could never match.
auto ensure_plain_type(const bool plain, const std::string& type, const std::string& context)
    -> void {
    if (plain && type != "*") {
        throw_error(child_context(context, "type"), "plain classifier requires type '*'");
    }
}

// The group classifier types only the atoms of groups, by the group's name, so an empty type could
// never match. Unknown names are accepted: a later version may know more groups.
auto ensure_group_name(const bool group, const std::string& type, const std::string& context)
    -> void {
    if (group && type.empty()) {
        throw_error(child_context(context, "type"), "group classifier requires a group name");
    }
}

[[nodiscard]] auto parse_atom_key(const Json& key_json, const std::string& context)
    -> AtomParameterKey {
    ensure_object(key_json, context);
    ensure_known_members(key_json, {"element", "classifier", "type"}, context);

    const auto element = require_named_string(key_json, "element", context);
    const auto classifier = require_named_string(key_json, "classifier", context);
    const auto type = require_named_string(key_json, "type", context);

    const auto classification = classifier_kind(atom_classification_kind_from_string, classifier,
                                                child_context(context, "classifier"));
    ensure_plain_type(classification == AtomParameterClassificationKind::plain, type, context);
    ensure_group_name(classification == AtomParameterClassificationKind::ionizable_group, type,
                      context);

    return AtomParameterKey{
        .atomic_number = atomic_number_from_symbol(element, child_context(context, "element")),
        .classification = classification,
        .type = type};
}

[[nodiscard]] auto parse_bond_type_key(const Json& key_json, const std::string& context)
    -> BondTypeKey {
    ensure_object(key_json, context);
    ensure_known_members(key_json, {"classifier", "type"}, context);

    const auto classifier = require_named_string(key_json, "classifier", context);
    const auto type = require_named_string(key_json, "type", context);

    const auto classification = classifier_kind(bond_classification_kind_from_string, classifier,
                                                child_context(context, "classifier"));
    ensure_plain_type(classification == BondParameterClassificationKind::plain, type, context);
    if (classification == BondParameterClassificationKind::coordination && type != "*") {
        throw_error(child_context(context, "type"), "coordination classifier requires type '*'");
    }

    return BondTypeKey{.classification = classification, .type = type};
}

[[nodiscard]] auto parse_bond_key(const Json& key_json, const std::string& context)
    -> BondParameterKey {
    ensure_object(key_json, context);
    ensure_known_members(key_json, {"atoms", "bond"}, context);
    const auto atoms_context = child_context(context, "atoms");
    const auto& atoms_json = required_member(key_json, "atoms", context);
    ensure_array(atoms_json, atoms_context);

    if (atoms_json.size() != 2) {
        throw_error(atoms_context, "must have exactly 2 atom objects");
    }

    const auto bond_context = child_context(context, "bond");
    return BondParameterKey{
        .first_atom = parse_atom_key(atoms_json[0], array_context(atoms_context, 0)),
        .second_atom = parse_atom_key(atoms_json[1], array_context(atoms_context, 1)),
        .bond = parse_bond_type_key(required_member(key_json, "bond", context), bond_context)};
}

template <typename Entry, typename KeyParser>
[[nodiscard]] auto parse_parameter_entries(const Json& root, const std::string& context,
                                           const std::string_view section, KeyParser parse_key)
    -> std::vector<Entry> {
    const auto* section_json = optional_member(root, section);

    if (section_json == nullptr) {
        return {};
    }

    const auto section_context = child_context(context, section);
    ensure_object(*section_json, section_context);
    ensure_known_members(*section_json, {"names", "data"}, section_context);

    const auto names = parse_names(*section_json, section_context);

    const auto data_context = child_context(section_context, "data");
    const auto& data_json = required_member(*section_json, "data", section_context);

    ensure_array(data_json, data_context);

    std::vector<Entry> entries;
    entries.reserve(data_json.size());

    for (std::size_t entry_index = 0; entry_index < data_json.size(); ++entry_index) {
        const auto entry_context = array_context(data_context, entry_index);
        const auto& entry_json = data_json[entry_index];

        ensure_object(entry_json, entry_context);
        ensure_known_members(entry_json, {"key", "values"}, entry_context);

        const auto key_context = child_context(entry_context, "key");
        const auto values_context = child_context(entry_context, "values");

        auto key = parse_key(required_member(entry_json, "key", entry_context), key_context);

        auto parameters = make_named_parameters(
            names, required_member(entry_json, "values", entry_context), values_context);

        entries.push_back(Entry{.key = std::move(key), .parameters = std::move(parameters)});
    }

    return entries;
}

// The format version first: which members a file may have depends on it, so a file of another
// version is refused as that, whatever else this reader would not accept of it. Files without a
// version are version 1.
auto require_format_version(const Json& root, const std::string& context) -> void {
    const auto* metadata = optional_member(root, "metadata");
    const auto* version =
        metadata != nullptr ? optional_member(*metadata, "format_version") : nullptr;
    if (version == nullptr) {
        return;
    }
    const auto version_context =
        child_context(child_context(context, "metadata"), "format_version");
    if (!version->is_number_integer()) {
        throw_error(version_context, "expected integer, got " + json_type_name(*version));
    }
    if (version->get<std::int64_t>() != 1) {
        throw ParseError{ParseErrorKind::unsupported,
                         version_context + ": unsupported format version " + version->dump() +
                             "; this version of ChargeFW reads format version 1"};
    }
}

[[nodiscard]] auto parse_parameter_set(const Json& root, const std::string& context)
    -> ParameterSet {
    ensure_object(root, context);
    require_format_version(root, context);
    ensure_known_members(root, {"metadata", "common", "atom", "bond"}, context);

    auto metadata = parse_metadata(root, context);
    auto common = parse_common_parameters(root, context);
    auto atom = AtomParameters{
        parse_parameter_entries<AtomParameterEntry>(root, context, "atom", parse_atom_key)};
    auto bond = BondParameters{
        parse_parameter_entries<BondParameterEntry>(root, context, "bond", parse_bond_key)};
    return ParameterSet{std::move(metadata), std::move(common), std::move(atom), std::move(bond)};
}

} // namespace

auto load_parameter_set_json(std::istream& input, std::string source_name) -> ParameterSet {
    // A stream that failed other than by reaching its end was not refused for its content.
    const auto require_readable = [&input] {
        if (input.bad() || (input.fail() && !input.eof())) {
            throw std::runtime_error{"failed to read the parameter set"};
        }
    };
    require_readable();
    try {
        const auto root = Json::parse(input);
        return parse_parameter_set(root, {});
    } catch (const ParseError& error) {
        throw ParseError{error.kind(), error.reason(), std::move(source_name)};
    } catch (const nlohmann::json::exception& error) {
        require_readable();
        // The library's message without its "[json.exception...] " prefix.
        const auto message = std::string_view{error.what()};
        const auto prefix = message.starts_with('[') ? message.find("] ") : std::string_view::npos;
        throw ParseError{ParseErrorKind::malformed,
                         "invalid JSON: " + std::string{prefix == std::string_view::npos
                                                            ? message
                                                            : message.substr(prefix + 2)},
                         std::move(source_name)};
    } catch (const std::invalid_argument& error) {
        // A value a parameter set cannot hold, which its types refuse.
        throw ParseError{ParseErrorKind::malformed, error.what(), std::move(source_name)};
    }
}

namespace {

[[nodiscard]] auto json_files_in_directory(const std::filesystem::path& directory)
    -> std::vector<std::filesystem::path> {
    if (!std::filesystem::exists(directory)) {
        throw std::invalid_argument{"parameter directory '" + directory.string() +
                                    "' does not exist"};
    }

    if (!std::filesystem::is_directory(directory)) {
        throw std::invalid_argument{"parameter path '" + directory.string() +
                                    "' is not a directory"};
    }

    std::vector<std::filesystem::path> files;

    for (const auto& entry : std::filesystem::directory_iterator{directory}) {
        if (!entry.is_regular_file()) {
            continue;
        }

        if (entry.path().extension() == ".json") {
            files.push_back(entry.path());
        }
    }

    std::ranges::sort(files);

    return files;
}

auto reject_duplicate_parameter_set_id(const std::set<std::string>& ids,
                                       const ParameterSet& parameter_set,
                                       const std::filesystem::path& source) -> void {
    if (ids.contains(std::string{parameter_set.id()})) {
        throw std::invalid_argument{"duplicate parameter set id '" +
                                    std::string{parameter_set.id()} + "' while loading '" +
                                    source.string() + "'"};
    }
}

auto append_parameter_sets_from_directory(std::vector<ParameterSet>& parameter_sets,
                                          std::set<std::string>& ids,
                                          const std::filesystem::path& directory) -> void {
    for (const auto& file : json_files_in_directory(directory)) {
        auto parameter_set = load_parameter_set_json_file(file);
        reject_duplicate_parameter_set_id(ids, parameter_set, file);
        ids.insert(std::string{parameter_set.id()});
        parameter_sets.push_back(std::move(parameter_set));
    }
}

auto append_parameter_sets_from_directory_if_present(std::vector<ParameterSet>& parameter_sets,
                                                     std::set<std::string>& ids,
                                                     const std::filesystem::path& directory)
    -> void {
    if (!std::filesystem::exists(directory)) {
        return;
    }

    if (!std::filesystem::is_directory(directory)) {
        // Keep the default-path diagnostic rather than the generic directory-loader message.
        throw std::runtime_error{"default parameter path '" + directory.string() +
                                 "' is not a directory"};
    }

    append_parameter_sets_from_directory(parameter_sets, ids, directory);
}

// Group parameter sets by method, each method's sets in the order automatic selection tries them.
auto sort_parameter_sets(std::vector<ParameterSet>& parameter_sets) -> void {
    std::ranges::sort(parameter_sets, [](const ParameterSet& first, const ParameterSet& second) {
        if (first.method_id() != second.method_id()) {
            return first.method_id() < second.method_id();
        }
        return first.priority() != second.priority() ? first.priority() > second.priority()
                                                     : first.id() < second.id();
    });
}

// The writer lays out documents like the bundled files: two-space indentation, with keys, names,
// and values each on one line. Strings and numbers are serialized by nlohmann/json, which writes
// the shortest number text that reads back as the same double.

[[nodiscard]] auto json_string(const std::string_view value) -> std::string {
    return Json(std::string{value}).dump();
}

[[nodiscard]] auto number_text(const double value) -> std::string {
    return Json(value).dump();
}

[[nodiscard]] auto join(const std::vector<std::string>& parts, const std::string_view separator)
    -> std::string {
    auto text = std::string{};
    for (const auto& part : parts) {
        if (!text.empty()) {
            text += separator;
        }
        text += part;
    }
    return text;
}

[[nodiscard]] auto names_text(const std::span<const NamedParameter> parameters) -> std::string {
    auto names = std::vector<std::string>{};
    names.reserve(parameters.size());
    for (const auto& parameter : parameters) {
        names.push_back(json_string(parameter.name));
    }
    return "[" + join(names, ", ") + "]";
}

[[nodiscard]] auto values_text(const std::span<const NamedParameter> parameters) -> std::string {
    auto values = std::vector<std::string>{};
    values.reserve(parameters.size());
    for (const auto& parameter : parameters) {
        values.push_back(number_text(parameter.value));
    }
    return "[" + join(values, ", ") + "]";
}

// Keys are checked against the rules the reader enforces, so that a written set always loads back.
// `wildcard` marks a classifier whose type is always "*" (plain, and the coordination bond key).
[[nodiscard]] auto key_classifier_text(const std::string_view classifier, const bool wildcard,
                                       const std::string& type) -> std::string {
    if (classifier == "unknown") {
        throw std::invalid_argument{"cannot write a parameter key with an unknown classifier"};
    }
    if (wildcard && type != "*") {
        throw std::invalid_argument{"cannot write a " + std::string{classifier} +
                                    " parameter key with type '" + type + "'; a " +
                                    std::string{classifier} + " key must have type '*'"};
    }
    return "\"classifier\": " + json_string(classifier) + ", \"type\": " + json_string(type);
}

[[nodiscard]] auto atom_key_text(const AtomParameterKey& key) -> std::string {
    auto element = std::string_view{"*"};
    if (key.atomic_number != 0) {
        try {
            element = core::element_symbol(key.atomic_number);
        } catch (const std::out_of_range&) {
            throw std::invalid_argument{"cannot write a parameter key with atomic number " +
                                        std::to_string(key.atomic_number)};
        }
    }
    if (key.classification == AtomParameterClassificationKind::ionizable_group &&
        key.type.empty()) {
        throw std::invalid_argument{"cannot write a group parameter key without a group name; a "
                                    "group key must name a group"};
    }
    return "{\"element\": " + json_string(element) + ", " +
           key_classifier_text(to_string(key.classification),
                               key.classification == AtomParameterClassificationKind::plain,
                               key.type) +
           "}";
}

[[nodiscard]] auto bond_type_key_text(const BondTypeKey& key) -> std::string {
    return "{" +
           key_classifier_text(to_string(key.classification),
                               key.classification == BondParameterClassificationKind::plain ||
                                   key.classification ==
                                       BondParameterClassificationKind::coordination,
                               key.type) +
           "}";
}

// The names shared by every entry of a section, which the format stores once.
template <typename Entry>
[[nodiscard]] auto section_names(const std::span<const Entry> entries,
                                 const std::string_view section)
    -> std::span<const NamedParameter> {
    const auto names = std::span<const NamedParameter>{entries.front().parameters};
    for (const auto& entry : entries) {
        if (!detail::same_names(entry.parameters, names)) {
            throw std::invalid_argument{
                "cannot write " + std::string{section} +
                " parameters whose entries have different parameter names; the JSON format "
                "lists one set of names per section"};
        }
    }
    return names;
}

[[nodiscard]] auto metadata_text(const ParameterSetMetadata& metadata) -> std::string {
    auto members = std::vector<std::string>{"    \"id\": " + json_string(metadata.id),
                                            "    \"method\": " + json_string(metadata.method_id)};
    for (const auto& [name, value] :
         {std::pair{"name", std::string_view{metadata.name}},
          std::pair{"publication", std::string_view{metadata.publication}},
          std::pair{"notes", std::string_view{metadata.notes}}}) {
        if (!value.empty()) {
            members.push_back("    \"" + std::string{name} + "\": " + json_string(value));
        }
    }
    // Optional members are written only when they differ from their defaults.
    if (metadata.priority != 0) {
        members.push_back("    \"priority\": " + std::to_string(metadata.priority));
    }
    return "  \"metadata\": {\n" + join(members, ",\n") + "\n  }";
}

[[nodiscard]] auto common_text(const CommonParameters& common) -> std::string {
    return "  \"common\": {\n    \"names\": " + names_text(common.parameters()) +
           ",\n    \"values\": " + values_text(common.parameters()) + "\n  }";
}

[[nodiscard]] auto atom_text(const AtomParameters& atom) -> std::string {
    auto entries = std::vector<std::string>{};
    entries.reserve(atom.size());
    for (const auto& entry : atom.entries()) {
        entries.push_back("      {\n        \"key\": " + atom_key_text(entry.key) +
                          ",\n        \"values\": " + values_text(entry.parameters) + "\n      }");
    }
    return "  \"atom\": {\n    \"names\": " + names_text(section_names(atom.entries(), "atom")) +
           ",\n    \"data\": [\n" + join(entries, ",\n") + "\n    ]\n  }";
}

[[nodiscard]] auto bond_text(const BondParameters& bond) -> std::string {
    auto entries = std::vector<std::string>{};
    entries.reserve(bond.size());
    for (const auto& entry : bond.entries()) {
        entries.push_back(
            "      {\n        \"key\": {\n          \"atoms\": [\n            " +
            atom_key_text(entry.key.first_atom) + ",\n            " +
            atom_key_text(entry.key.second_atom) +
            "\n          ],\n          \"bond\": " + bond_type_key_text(entry.key.bond) +
            "\n        },\n        \"values\": " + values_text(entry.parameters) + "\n      }");
    }
    return "  \"bond\": {\n    \"names\": " + names_text(section_names(bond.entries(), "bond")) +
           ",\n    \"data\": [\n" + join(entries, ",\n") + "\n    ]\n  }";
}

[[nodiscard]] auto parameter_set_text(const ParameterSet& set) -> std::string {
    auto sections = std::vector<std::string>{metadata_text(set.metadata())};
    if (!set.common().empty()) {
        sections.push_back(common_text(set.common()));
    }
    if (!set.atom().empty()) {
        sections.push_back(atom_text(set.atom()));
    }
    if (!set.bond().empty()) {
        sections.push_back(bond_text(set.bond()));
    }
    return "{\n" + join(sections, ",\n") + "\n}\n";
}

} // namespace

auto load_parameter_set_json_file(const std::filesystem::path& path) -> ParameterSet {
    std::ifstream input{path};

    if (!input) {
        throw std::runtime_error{"failed to open parameter file '" + path.string() + "'"};
    }

    return load_parameter_set_json(input, path.string());
}

auto save_parameter_set_json(const ParameterSet& set, std::ostream& output) -> void {
    // Build the whole document first, so a set that cannot be written leaves the stream untouched.
    std::print(output, "{}", parameter_set_text(set));
}

auto load_parameter_sets_json_directory(const std::filesystem::path& directory)
    -> std::vector<ParameterSet> {
    std::vector<ParameterSet> parameter_sets;
    std::set<std::string> ids;

    append_parameter_sets_from_directory(parameter_sets, ids, directory);

    sort_parameter_sets(parameter_sets);
    return parameter_sets;
}

auto load_default_parameter_sets() -> std::vector<ParameterSet> {
    std::vector<ParameterSet> parameter_sets;
    std::set<std::string> ids;

    try {
        for (const auto& directory : default_parameter_directories()) {
            append_parameter_sets_from_directory_if_present(parameter_sets, ids, directory);
        }
    } catch (const std::invalid_argument& error) {
        // Two bundled files with one ID: the installation is wrong, not an argument.
        throw std::runtime_error{error.what()};
    }

    if (parameter_sets.empty()) {
        auto searched = std::string{};
        for (const auto& directory : default_parameter_directories()) {
            searched += (searched.empty() ? "'" : ", '") + directory.string() + "'";
        }
        throw std::runtime_error{"no bundled parameter sets were found in " + searched};
    }

    sort_parameter_sets(parameter_sets);
    return parameter_sets;
}

} // namespace chargefw::parameters

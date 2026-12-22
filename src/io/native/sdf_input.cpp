#include <chargefw/io/sdf_input.h>

#include "common_input.h"
#include "io/parse_context.h"
#include "mol_record_parser.h"

#include <chargefw/io/parse_error.h>

#include <cstddef>
#include <istream>
#include <memory>
#include <optional>
#include <string>
#include <utility>

namespace chargefw::io {
namespace {

// Blank lines may begin a record with an empty title, so whitespace is skipped only to detect
// trailing whitespace at the end of the file and is otherwise restored.
auto at_end_of_records(std::istream& input) -> bool {
    if (native::common_input::at_end(input)) {
        return true;
    }
    const auto start = input.tellg();
    if (start == std::istream::pos_type(-1)) {
        return false; // Not seekable, and at_end() found a character.
    }

    input >> std::ws;
    if (input.eof()) {
        return true;
    }
    io::detail::require_readable(input);
    input.seekg(start);
    return false;
}

auto consume_to_sdf_delimiter(std::istream& input, std::size_t& line_number) -> void {
    while (const auto line = native::common_input::try_read_line(input, line_number)) {
        if (*line == "$$$$") {
            return;
        }
    }
}

} // namespace

SdfReader::SdfReader(std::istream& input, std::string source_name)
    : input_{std::addressof(input)}, source_{std::move(source_name)} {}

auto SdfReader::next() -> std::optional<ImportedMoleculeRecord> {
    if (at_end_of_records(*input_)) {
        if (record_index_ == 0) {
            throw ParseError{ParseErrorKind::no_records,
                             "no SDF molecule record found",
                             {.source_name = source_}};
        }
        return std::nullopt;
    }

    const auto identity = MoleculeRecordIdentity{
        .source_name = source_, .record_index = record_index_++, .record_id = {}};
    auto result = native::mol_input::parse_mol(*input_, identity, line_);
    result.import_metadata->format = MolecularSourceFormat::sdf;
    try {
        consume_to_sdf_delimiter(*input_, line_);
    } catch (...) {
        native::common_input::rethrow_with_context(result.identity, line_);
    }
    return result;
}

} // namespace chargefw::io

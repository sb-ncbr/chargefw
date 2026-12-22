#include "io/read_records.h"

#include <chargefw/io/json_input.h>
#include <chargefw/io/mmcif_input.h>
#include <chargefw/io/mol2_input.h>
#include <chargefw/io/mol_input.h>
#include <chargefw/io/pdb_input.h>
#include <chargefw/io/sdf_input.h>

#include <istream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::io::detail {
namespace {

template <typename Reader> auto read_all(Reader reader) -> std::vector<ImportedMoleculeRecord> {
    auto records = std::vector<ImportedMoleculeRecord>{};
    while (auto record = reader.next()) {
        records.push_back(std::move(*record));
    }
    return records;
}

} // namespace

auto read_records(std::istream& input, const MolecularSourceFormat format, std::string source_name,
                  const StructureOptions& options) -> std::vector<ImportedMoleculeRecord> {
    switch (format) {
    case MolecularSourceFormat::mol:
        return read_all(MolReader{input, std::move(source_name)});
    case MolecularSourceFormat::sdf:
        return read_all(SdfReader{input, std::move(source_name)});
    case MolecularSourceFormat::mol2:
        return read_all(Mol2Reader{input, std::move(source_name)});
    case MolecularSourceFormat::molecule_json:
        return read_all(JsonReader{input, std::move(source_name), options.conformers});
    case MolecularSourceFormat::pdb:
        return read_all(PdbReader{input, std::move(source_name), options});
    case MolecularSourceFormat::mmcif:
        return read_all(MmcifReader{input, std::move(source_name), options});
    }
    throw std::logic_error{"unknown molecular source format"};
}

} // namespace chargefw::io::detail

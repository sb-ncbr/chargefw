#pragma once

#include <chargefw/io/molecule_record.h>
#include <chargefw/io/structure_options.h>

#include <istream>
#include <string>
#include <vector>

namespace chargefw::io::detail {

// Every record of the input. Molecule JSON uses only the conformer option, and MOL, SDF, and MOL2
// use none.
[[nodiscard]] auto read_records(std::istream& input, MolecularSourceFormat format,
                                std::string source_name, const StructureOptions& options)
    -> std::vector<ImportedMoleculeRecord>;

} // namespace chargefw::io::detail

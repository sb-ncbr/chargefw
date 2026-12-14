#pragma once

#include <chargefw/io/molecule_record.h>
#include <chargefw/io/structure_options.h>

#include "bonds.h"
#include "selection.h"

#include <gemmi/model.hpp>

#include <cstddef>
#include <span>
#include <string>
#include <vector>

namespace chargefw::io::gemmi::structure_import {

// explicit_bonds are the bonds read from the file, when the bond strategy reads them. The record
// receives the warnings about them too.
[[nodiscard]] auto make_record(const ::gemmi::Structure& structure,
                               std::span<const selection::SelectedModel> selected_models,
                               MoleculeRecordIdentity identity, const StructureOptions& options,
                               bonds::ExplicitBonds explicit_bonds, std::string name,
                               MolecularSourceFormat format,
                               std::vector<SourceConformerReference> source_conformers,
                               SourceConnectivity source_connectivity) -> ImportedMoleculeRecord;

} // namespace chargefw::io::gemmi::structure_import

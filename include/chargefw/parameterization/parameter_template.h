#pragma once

#include <chargefw/features/prepared_molecule_collection.h>
#include <chargefw/parameters/models/parameter_key.h>
#include <chargefw/parameters/models/parameter_set.h>
#include <chargefw/parameters/models/parameter_set_metadata.h>

#include <string>
#include <vector>

namespace chargefw::parameterization {

// The parameter names a template gives its common parameters and each of its atom and bond entries.
struct ParameterNames {
    std::vector<std::string> common;
    std::vector<std::string> atom;
    std::vector<std::string> bond;
};

// A parameter set with an entry for every atom type and bond type that occurs in `molecules` under
// the given classifiers, the given parameter names, and all values zero. Atom entries are made only
// when `names.atom` is not empty, and bond entries only when `names.bond` is not empty; the atom
// keys of a bond entry use `atom_types`. Entries are ordered by atomic number, then type (with
// `groups`, the group entries first), so the same molecules and classifiers always give the same
// layout. Every atom and bond of `molecules`
// matches an entry under strict matching. `metadata` must name the method.
//
// `bond_types` classifies the bonds and cannot be the coordination classifier. With
// `coordination_bonds`, the template also has a bond entry with the coordination classifier for
// every pair of atom types that a coordination bond of `molecules` joins, so every coordination
// bond matches an entry; it is for methods that support coordination bonds. Without it, the
// template has no such entry, and the coordination bonds are not used.
//
// `atom_types` must type every atom, so it cannot be the group classifier. With `groups`, every
// atom of an ionizable group gets an entry with the group classifier (its element and group), and
// these entries come first; the other atoms get entries under `atom_types` behind them. The atom
// keys of bond entries always use `atom_types`.
[[nodiscard]] auto make_parameter_template(const features::PreparedMoleculeCollection& molecules,
                                           const ParameterNames& names,
                                           parameters::AtomParameterClassificationKind atom_types,
                                           parameters::BondParameterClassificationKind bond_types,
                                           parameters::ParameterSetMetadata metadata,
                                           bool coordination_bonds = false, bool groups = false)
    -> parameters::ParameterSet;

} // namespace chargefw::parameterization

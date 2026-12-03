#include "support/test_exceptions.h"

#include <chargefw/core/bond.h>
#include <chargefw/core/molecule.h>
#include <chargefw/io/component_dictionary.h>
#include <chargefw/io/mmcif_input.h>
#include <chargefw/io/molecule_record.h>
#include <chargefw/io/parse_error.h>
#include <optional>
#include <snitch/snitch.hpp>

#include <format>
#include <memory>
#include <ranges>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace io = chargefw::io;
namespace {

// mmCIF data block opening with the atom-site loop header shared by these fixtures; each fixture
// appends its own atom rows.
[[nodiscard]] auto atom_site_header(const std::string_view block_name) -> std::string {
    return "data_" + std::string{block_name} + "\nloop_\n" + R"cif(_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num)cif";
}

[[nodiscard]] auto read_first(const std::string& text, const io::StructureOptions& options)
    -> chargefw::core::Molecule {
    std::istringstream input{text};
    auto reader = io::MmcifReader{input, {}, options};
    auto record = reader.next();
    REQUIRE(record.has_value());
    return std::move(record->molecule);
}

} // namespace

static_assert(!std::is_copy_constructible_v<io::MmcifReader> &&
              !std::is_copy_assignable_v<io::MmcifReader>);
static_assert(std::is_move_constructible_v<io::MmcifReader>);

TEST_CASE("mmCIF hybrid chooses histidine and arginine bond orders per residue", "[io][mmcif]") {
    auto sites = atom_site_header("protonation") + "\n";
    auto serial = 0;
    const auto residue = [&](const int seq, const std::string_view comp,
                             const std::string_view atoms) {
        for (const auto part : std::views::split(atoms, ' ')) {
            const auto atom = std::string_view{part};
            // Unique author labels let the assertions address bonds across repeated components.
            sites +=
                std::format("ATOM {0} {1} {2} . {3} A {4} ? {0} 0 0 1 20 0 {4} {3} A {2}_{4} 1\n",
                            ++serial, atom.front(), atom, comp, seq);
        }
    };
    residue(1, "HIS", "CB CG ND1 CD2 CE1 NE2 HD2 HE1 HD1");
    residue(2, "HIS", "CB CG ND1 CD2 CE1 NE2 HD2 HE1 HE2");
    residue(3, "HIS", "CG ND1 CD2 CE1 NE2 HD2 HE1 HD1");        // Missing CB.
    residue(4, "HIS", "CB CG ND1 CD2 CE1 NE2 HD2 HE1 HD1 HE2"); // Both H but no positive charge.
    residue(5, "ARG", "CG CD HD2 HD3 NE CZ NH1 NH2 HH11 HH12 HH21 HH22");
    const auto input = sites + R"cif(#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
HIS CG ND1 SING
HIS CG CD2 DOUB
HIS CD2 NE2 SING
HIS NE2 CE1 SING
HIS CE1 ND1 DOUB
ARG NE CZ SING
ARG CZ NH1 SING
ARG CZ NH2 DOUB
)cif";
    using enum chargefw::core::BondOrder;
    using Strategy = io::BondStrategy;
    for (const auto strategy : {Strategy::hybrid, Strategy::explicit_bonds}) {
        const auto hybrid = strategy == Strategy::hybrid;
        CAPTURE(hybrid);
        const auto molecule = read_first(input, {.bonds = strategy});
        const auto order = [&](const std::string_view first, const std::string_view second) {
            for (const auto& bond : molecule.bonds()) {
                const auto a = molecule.atom(bond.first_atom_index()).name();
                const auto b = molecule.atom(bond.second_atom_index()).name();
                if ((first == a && second == b) || (first == b && second == a)) {
                    return std::optional{bond.order()};
                }
            }
            return std::optional<chargefw::core::BondOrder>{};
        };
        CHECK(order("CE1_1", "ND1_1") == (hybrid ? SINGLE : DOUBLE));
        CHECK(order("CE1_1", "NE2_1") == (hybrid ? DOUBLE : SINGLE));
        for (const auto seq : {2, 3, 4}) {
            CAPTURE(seq);
            CHECK(order(std::format("CE1_{}", seq), std::format("ND1_{}", seq)) == DOUBLE);
            CHECK(order(std::format("CE1_{}", seq), std::format("NE2_{}", seq)) == SINGLE);
        }
        CHECK(order("CZ_5", "NE_5") == (hybrid ? DOUBLE : SINGLE));
        CHECK(order("CZ_5", "NH2_5") == (hybrid ? SINGLE : DOUBLE));
        CHECK(order("CZ_5", "NH1_5") == SINGLE);
    }
}

TEST_CASE("mmCIF input preserves arbitrary atom-site IDs and label namespaces", "[io][mmcif]") {
    const auto header = R"cif(data_ids
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.label_entity_id
_atom_site.pdbx_PDB_model_num
)cif";
    std::istringstream input{
        std::string{header} +
        "HETATM Csite C L1 . LIG LA 7 ? 0 0 0 1 20 0 17 AUTH AC A1 E1 1\n"
        "HETATM 001 O L2 B LIG LA 7 ? 1 0 0 1 20 0 17 AUTH AC A2 E1 1\n"
        "HETATM 9223372036854775808 N L3 . LIG LA 7 ? 2 0 0 1 20 0 17 AUTH AC A3 E1 1\n"
        "HETATM '.' C L4 . LIG LA 7 ? 3 0 0 1 20 0 17 AUTH AC A4 E1 1\n"
        "HETATM '?' O L5 . LIG LA 7 ? 4 0 0 1 20 0 17 AUTH AC A5 E1 1\n#\n"};
    auto reader = io::MmcifReader{input};
    const auto record = reader.next();
    REQUIRE(record.has_value());
    REQUIRE(record->import_metadata.has_value());
    const auto& mapping = *record->import_metadata;
    REQUIRE(mapping.atoms.size() == 5);
    CHECK(mapping.atoms[0].id == "Csite");
    CHECK(mapping.atoms[1].id == "001");
    CHECK(mapping.atoms[2].id == "9223372036854775808");
    CHECK(mapping.atoms[3].id == ".");
    CHECK(mapping.atoms[4].id == "?");
    REQUIRE(mapping.atoms[0].structural_labels != nullptr);
    CHECK(mapping.atoms[0].structural_labels->author.atom == "A1");
    CHECK(mapping.atoms[0].structural_labels->author.chain == "AC");
    CHECK(mapping.atoms[0].structural_labels->label.atom == "L1");
    CHECK(mapping.atoms[0].structural_labels->label.chain == "LA");
    CHECK(mapping.atoms[1].structural_labels->alternate_location == "B");

    for (const auto missing : {".", "?"}) {
        std::istringstream missing_input{"data_missing\nloop_\n_atom_site.id\n" +
                                         std::string{missing} + "\n"};
        auto missing_reader = io::MmcifReader{missing_input};
        CHECK_THROWS_AS(missing_reader.next(), std::runtime_error);
    }

    std::istringstream duplicate{
        std::string{header} +
        "HETATM duplicate C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 E1 1\n"
        "HETATM 'duplicate' O O1 . LIG A 1 ? 1 0 0 1 20 0 1 LIG A O1 E1 1\n#\n"};
    auto duplicate_reader = io::MmcifReader{duplicate};
    CHECK_THROWS_AS(duplicate_reader.next(), std::runtime_error);

    std::istringstream long_value{atom_site_header("long") +
                                  "\nHETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 1\n#\n"
                                  "_struct.title " +
                                  std::string(5000, 'x') + "\n"};
    auto long_reader = io::MmcifReader{long_value};
    const auto long_record = long_reader.next();
    REQUIRE(long_record.has_value());
    CHECK(long_record->molecule.atoms().size() == 1);

    for (const auto model_id : {"+1", ".", "?"}) {
        std::istringstream model_input{
            std::string{header} + "HETATM source C L1 . LIG LA 7 ? 0 0 0 1 20 0 17 AUTH AC A1 E1 " +
            model_id + "\n#\n"};
        auto model_reader = io::MmcifReader{model_input};
        const auto model_record = model_reader.next();
        REQUIRE(model_record.has_value());
        REQUIRE(model_record->import_metadata.has_value());
        REQUIRE(model_record->import_metadata->conformers.size() == 1);
        CHECK(model_record->import_metadata->conformers[0].id == model_id);
    }
}

TEST_CASE("mmCIF templates use canonical labels and reject ambiguous selected names",
          "[io][mmcif]") {
    const auto make_input = [](const std::string_view atom_rows) {
        return atom_site_header("canonical") + "\n" + std::string{atom_rows} + "\n#\n";
    };

    std::istringstream input{make_input("ATOM 1 N N . ALA A 1 ? 0 0 0 1 20 0 9 AUTHOR A N1 1\n"
                                        "ATOM 2 C CA . ALA A 1 ? 1 0 0 1 20 0 9 AUTHOR A CA1 1")};
    auto reader = io::MmcifReader{input, {}, {.bonds = io::BondStrategy::templates}};
    const auto record = reader.next();
    REQUIRE(record.has_value());
    CHECK(record->molecule.atom(0).name() == "N1");
    CHECK(record->molecule.atom(1).name() == "CA1");
    REQUIRE(record->molecule.bond_count() == 1);
    CHECK(record->molecule.bond(0).order() == chargefw::core::BondOrder::SINGLE);
    REQUIRE(record->import_metadata.has_value());
    CHECK(record->import_metadata->components[0].component_id == "ALA");
    CHECK(record->import_metadata->atoms[0].structural_labels->label.atom == "N");
    CHECK(record->import_metadata->atoms[0].structural_labels->author.atom == "N1");

    std::istringstream terminal{
        make_input("ATOM 1 H H3 . PRO A 1 ? 0 0 0 1 20 0 9 AUTHOR A THIRD 1\n"
                   "ATOM 2 N N . PRO A 1 ? 1 0 0 1 20 0 9 AUTHOR A NITROGEN 1\n"
                   "ATOM 3 H H2 . PRO A 1 ? 2 0 0 1 20 0 9 AUTHOR A SECOND 1\n"
                   "ATOM 4 C CA . PRO A 1 ? 3 0 0 1 20 0 9 AUTHOR A ALPHA 1\n"
                   "ATOM 5 C CD . PRO A 1 ? 4 0 0 1 20 0 9 AUTHOR A DELTA 1\n"
                   "ATOM 6 H H1 . PRO A 1 ? 5 0 0 1 20 0 9 AUTHOR A FIRST 1")};
    auto terminal_reader = io::MmcifReader{terminal, {}, {.bonds = io::BondStrategy::templates}};
    const auto terminal_record = terminal_reader.next();
    REQUIRE(terminal_record.has_value());
    CHECK(terminal_record->molecule.atom_count() == 6);
    CHECK(terminal_record->molecule.bond_count() == 5);
    for (const auto& bond : terminal_record->molecule.bonds()) {
        CHECK(bond.first_atom_index() == 1);
        CHECK(bond.order() == chargefw::core::BondOrder::SINGLE);
    }
    CHECK(terminal_record->molecule.atom(0).name() == "THIRD");
    CHECK(terminal_record->molecule.atom(1).name() == "NITROGEN");
    CHECK(terminal_record->molecule.atom(1).formal_charge() == 0);
    CHECK(terminal_record->import_metadata->components[0].component_id == "PRO");

    auto explicit_input = make_input("ATOM 1 N N . ALA A 1 ? 0 0 0 1 20 0 9 AUTHOR A N1 1\n"
                                     "ATOM 2 C CA . ALA A 1 ? 1 0 0 1 20 0 9 AUTHOR A CA1 1");
    explicit_input += R"cif(loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
ALA N CA SING
#
)cif";
    std::istringstream explicit_stream{explicit_input};
    auto explicit_reader =
        io::MmcifReader{explicit_stream, {}, {.bonds = io::BondStrategy::explicit_bonds}};
    const auto explicit_record = explicit_reader.next();
    REQUIRE(explicit_record.has_value());
    REQUIRE(explicit_record->molecule.bond_count() == 1);
    CHECK(explicit_record->molecule.bond(0).order() == chargefw::core::BondOrder::SINGLE);
    CHECK(explicit_record->import_warnings.empty());

    std::istringstream fallback{make_input("ATOM 1 N . . . A 1 ? 0 0 0 1 20 0 9 ALA A N 1\n"
                                           "ATOM 2 C . . . A 1 ? 1 0 0 1 20 0 9 ALA A CA 1")};
    auto fallback_reader = io::MmcifReader{fallback, {}, {.bonds = io::BondStrategy::templates}};
    const auto fallback_record = fallback_reader.next();
    REQUIRE(fallback_record.has_value());
    CHECK(fallback_record->molecule.bond_count() == 1);
    CHECK(fallback_record->import_metadata->components[0].component_id == "ALA");

    std::istringstream ambiguous{make_input("HETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 9 LIG A X1 1\n"
                                            "HETATM 2 O C1 . LIG A 1 ? 1 0 0 1 20 0 9 LIG A X2 1")};
    auto ambiguous_reader = io::MmcifReader{ambiguous};
    CHECK_THROWS_AS(ambiguous_reader.next(), std::runtime_error);

    // Rows that no alternate location tells apart are not alternatives.
    std::istringstream repeated{make_input("HETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 9 LIG A X1 1\n"
                                           "HETATM 2 C C1 . LIG A 1 ? 1 0 0 1 20 0 9 LIG A X1 1")};
    auto repeated_reader = io::MmcifReader{repeated};
    CHECK_THROWS_AS(repeated_reader.next(), io::ParseError);

    // Label names tell atoms apart where the author names do not, and a connection names its
    // residues and atoms by label. The alternate of C1 that is not read has the author name
    // and the location of C2.
    std::istringstream labeled{make_input("HETATM 1 C C1 A LIG A 1 ? 0 0 0 1 20 0 9 DRG A X1 1\n"
                                          "HETATM 2 C C1 B LIG A 1 ? 0 1 0 1 20 0 9 DRG A C2 1\n"
                                          "HETATM 3 C C2 B LIG A 1 ? 1 0 0 1 20 0 9 DRG A X1 1") +
                               R"cif(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_ptnr2_label_alt_id
link covale A LIG 1 C1 A LIG 1 C2 B
#
)cif"};
    auto labeled_reader = io::MmcifReader{labeled, {}, {.bonds = io::BondStrategy::explicit_bonds}};
    const auto labeled_record = labeled_reader.next();
    REQUIRE(labeled_record.has_value());
    REQUIRE(labeled_record->molecule.atom_count() == 2);
    CHECK(labeled_record->import_metadata->atoms[0].structural_labels->label.atom == "C1");
    CHECK(labeled_record->import_metadata->atoms[1].structural_labels->label.atom == "C2");
    REQUIRE(labeled_record->molecule.bond_count() == 1);
    CHECK(labeled_record->molecule.bond(0).second_atom_index() == 1);

    std::istringstream alternates{
        make_input("HETATM 1 C C1 A LIG A 1 ? 0 0 0 1 20 0 9 LIG A X1 1\n"
                   "HETATM 2 C C1 B LIG A 1 ? 1 0 0 1 20 0 9 LIG A X1 1")};
    auto alternate_reader = io::MmcifReader{alternates};
    const auto alternate_record = alternate_reader.next();
    REQUIRE(alternate_record.has_value());
    CHECK(alternate_record->molecule.atom_count() == 1);
}

TEST_CASE("mmCIF input reads one residue of alternative residues at a position", "[io][mmcif]") {
    // SER and PRO are alternatives at A 2 with coincident backbone atoms; GLY at 2A is a neighbor.
    std::istringstream input{atom_site_header("alternatives") + R"cif(
ATOM 1 N N A SER A 2 ? 0.000 0.000 0.000 0.4 20.0 0 2 SER A N 1
ATOM 2 C CA A SER A 2 ? 1.458 0.000 0.000 0.4 20.0 0 2 SER A CA 1
ATOM 3 C CB A SER A 2 ? 1.990 1.430 0.000 0.4 20.0 0 2 SER A CB 1
ATOM 4 N N C PRO A 2 ? 0.000 0.000 0.000 0.6 20.0 0 2 PRO A N 1
ATOM 5 C CA C PRO A 2 ? 1.458 0.000 0.000 0.6 20.0 0 2 PRO A CA 1
ATOM 6 C CD C PRO A 2 ? -0.700 1.300 0.000 0.6 20.0 0 2 PRO A CD 1
ATOM 7 N N . GLY A 3 A 3.000 0.000 0.000 1.0 20.0 0 2 GLY A N 1
#
)cif"};

    auto reader = io::MmcifReader{input, {}, {.bonds = io::BondStrategy::templates}};
    const auto record = reader.next();
    REQUIRE(record.has_value());
    REQUIRE(record->import_metadata.has_value());
    const auto& metadata = *record->import_metadata;
    CHECK(metadata.components ==
          std::vector<io::SourceComponentInstance>{{"SER", {0, 1, 2}}, {"GLY", {3}}});
    const auto ids = metadata.atoms |
                     std::views::transform([](const auto& atom) { return atom.id.value_or(""); }) |
                     std::ranges::to<std::vector<std::string>>();
    CHECK(ids == std::vector<std::string>{"1", "2", "3", "7"});
    // N-CA and CA-CB of SER; the N-CD bond of PRO is omitted with its atoms.
    CHECK(record->molecule.bond_count() == 2);

    // Residues without sequence numbers are not alternatives of each other.
    std::istringstream unnumbered{atom_site_header("unnumbered") + R"cif(
HETATM 1 C C1 . LIG B . ? 0.0 0.0 0.0 1.0 20.0 0 . LIG A C1 1
HETATM 2 NA NA . NA C . ? 5.0 0.0 0.0 1.0 20.0 0 . NA A NA 1
#
)cif"};
    auto unnumbered_reader = io::MmcifReader{unnumbered};
    const auto unnumbered_record = unnumbered_reader.next();
    REQUIRE(unnumbered_record.has_value());
    CHECK(unnumbered_record->molecule.atom_count() == 2);
}

TEST_CASE("mmCIF input preserves records, models, selection, and bond strategy", "[io][mmcif]") {
    std::istringstream input{atom_site_header("first") + R"cif(
ATOM 1 C CA . ALA A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 ALA A CA 1
HETATM 2 C C1 . LIG A 2 ? 1.0 0.0 0.0 1.0 20.0 0 2 LIG A C1 1
HETATM 3 O O . HOH A 3 ? 2.0 0.0 0.0 1.0 20.0 0 3 HOH A O 1
ATOM 4 C CA . ALA A 1 ? 0.1 0.0 0.0 1.0 20.0 0 1 ALA A CA 2
HETATM 5 C C1 . LIG A 2 ? 1.1 0.0 0.0 1.0 20.0 0 2 LIG A C1 2
HETATM 6 O O . HOH A 3 ? 2.1 0.0 0.0 1.0 20.0 0 3 HOH A O 2
#
)cif" + atom_site_header("second") +
                             R"cif(
ATOM 1 O O . HOH B 1 ? 3.0 0.0 0.0 1.0 20.0 0 1 HOH B O 1
#
loop_
_sb_ncbr_partial_atomic_charges.type_id
_sb_ncbr_partial_atomic_charges.atom_id
_sb_ncbr_partial_atomic_charges.charge
1 1 -0.8
#
)cif"};

    auto reader = io::MmcifReader{input, "structure.cif"};
    const auto first = reader.next();
    REQUIRE(first.has_value());
    CHECK(first->identity.source_name == "structure.cif");
    CHECK(first->identity.record_index == 0);
    CHECK(first->identity.record_id == "first");
    CHECK(first->molecule.atom_count() == 3);
    CHECK(first->molecule.bond_count() == 0);
    CHECK(first->molecule.conformer_count() == 2);
    CHECK(first->molecule.conformer(1)[0].x == 0.1);
    CHECK(first->import_warnings.empty());

    const auto second = reader.next();
    REQUIRE(second.has_value());
    CHECK(second->identity.record_index == 1);
    CHECK(second->identity.record_id == "second");
    CHECK(second->molecule.atom_count() == 1);
    // Charges in the file are not calculation input.
    REQUIRE(second->import_warnings.size() == 1);
    CHECK(second->import_warnings.front().kind ==
          chargefw::io::ImportIssueKind::partial_charges_ignored);
    CHECK_FALSE(reader.next().has_value());

    std::istringstream deferred_error_input{atom_site_header("valid") + R"cif(
ATOM 1 C CA . ALA A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 ALA A CA 1
#
)cif" + atom_site_header("invalid") + R"cif(
ATOM 1 Xx CA . ALA A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 ALA A CA 1
#
)cif"};
    auto deferred_error_reader = io::MmcifReader{deferred_error_input};
    REQUIRE(deferred_error_reader.next().has_value());
    CHECK_THROWS_AS(deferred_error_reader.next(), std::runtime_error);

    std::istringstream filtered_input{atom_site_header("filtered") + R"cif(
ATOM 1 C CA . ALA A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 ALA A CA 1
HETATM 2 C C1 . LIG A 2 ? 1.0 0.0 0.0 1.0 20.0 0 2 LIG A C1 1
HETATM 3 O O . HOH A 3 ? 2.0 0.0 0.0 1.0 20.0 0 3 HOH A O 1
#
)cif"};
    auto filtered =
        io::MmcifReader{filtered_input, {}, {.selection = io::RecordSelection::polymers}};
    const auto filtered_record = filtered.next();
    REQUIRE(filtered_record.has_value());
    CHECK(filtered_record->molecule.atom_count() == 2);

    const auto strategy_input = atom_site_header("connectivity") + R"cif(
HETATM 1 C C1 . LIG A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 LIG A C1 1
HETATM 2 O O1 . LIG A 1 ? 1.0 0.0 0.0 1.0 20.0 0 1 LIG A O1 1
HETATM 3 C C2 . LIG B 1 ? 2.0 0.0 0.0 1.0 20.0 0 1 LIG B C2 1
HETATM 4 O O2 . LIG B 1 ? 3.0 0.0 0.0 1.0 20.0 0 1 LIG B O2 1
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 O1 DOUB
LIG C2 O2 SING
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_value_order
link1 covale A LIG 1 O1 B LIG 1 C2 doub
link2 covale A LIG 1 C1 B LIG 1 O2 ?
#
)cif";
    const auto read_strategy = [&](const io::BondStrategy strategy) {
        return read_first(strategy_input, {.bonds = strategy});
    };

    CHECK(read_strategy(io::BondStrategy::none).bond_count() == 0);
    const auto explicit_molecule = read_strategy(io::BondStrategy::explicit_bonds);
    REQUIRE(explicit_molecule.bond_count() == 4);
    CHECK(explicit_molecule.bond(0).order() == chargefw::core::BondOrder::DOUBLE);
    CHECK(explicit_molecule.bond(1).order() == chargefw::core::BondOrder::SINGLE);
    // Connections between residues take their pdbx_value_order, single when it is missing.
    CHECK(explicit_molecule.bond(2).order() == chargefw::core::BondOrder::DOUBLE);
    CHECK(explicit_molecule.bond(3).order() == chargefw::core::BondOrder::SINGLE);
    CHECK(read_strategy(io::BondStrategy::hybrid).bond_count() == 4);

    // An aromatic connection is read as a single bond, with a warning.
    auto aromatic_connection_input = strategy_input;
    aromatic_connection_input.replace(aromatic_connection_input.find(" doub\n"), 5, " arom");
    std::istringstream aromatic_connection{aromatic_connection_input};
    const auto aromatic_record =
        io::MmcifReader{aromatic_connection, {}, {.bonds = io::BondStrategy::explicit_bonds}}
            .next();
    REQUIRE(aromatic_record.has_value());
    CHECK(aromatic_record->molecule.bond(2).order() == chargefw::core::BondOrder::SINGLE);
    REQUIRE(aromatic_record->import_warnings.size() == 1);
    CHECK(aromatic_record->import_warnings[0].kind ==
          chargefw::io::ImportIssueKind::aromatic_bonds_converted);

    // A connection to an atom of a symmetry-related copy is not a bond of this molecule.
    const auto read_connection = [](const std::string_view second_symmetry) {
        std::istringstream connection_input{atom_site_header("symmetry") + R"cif(
HETATM 1 S S1 . LIG A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 LIG A S1 1
HETATM 2 S S2 . LIG B 1 ? 15.0 0.0 0.0 1.0 20.0 0 1 LIG B S2 1
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_symmetry
disulf1 disulf A LIG 1 S1 1_555 B LIG 1 S2 )cif" +
                                            std::string{second_symmetry} + "\n#\n"};
        auto record =
            io::MmcifReader{connection_input, {}, {.bonds = io::BondStrategy::explicit_bonds}}
                .next();
        REQUIRE(record.has_value());
        return std::move(*record);
    };
    const auto same_copy = read_connection("1_555");
    CHECK(same_copy.molecule.bond_count() == 1);
    CHECK(same_copy.import_warnings.empty());
    const auto other_copy = read_connection("2_555");
    CHECK(other_copy.molecule.bond_count() == 0);
    REQUIRE(other_copy.import_warnings.size() == 1);
    CHECK(other_copy.import_warnings.front().kind ==
          chargefw::io::ImportIssueKind::symmetry_connections_ignored);

    // ChargeFW has a template for ALA and none for LIG.
    const auto duplicate_input = [](const std::string_view component_bond) {
        const auto component = component_bond.substr(0, component_bond.find(' '));
        return atom_site_header("duplicate") + std::format(R"cif(
ATOM 1 N N . {0} A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 {0} A N 1
ATOM 2 C CA . {0} A 1 ? 1.0 0.0 0.0 1.0 20.0 0 1 {0} A CA 1
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
{1}
#
)cif",
                                                           component, component_bond);
    };
    const auto read_duplicate_bond = [&](const io::BondStrategy strategy,
                                         const std::string_view component_bond) {
        const auto molecule = read_first(duplicate_input(component_bond), {.bonds = strategy});
        REQUIRE(molecule.bond_count() == 1);
        return molecule.bond(0);
    };

    // The template gives the order of a bond it has, unless only the file's bonds are read.
    for (const auto strategy : {io::BondStrategy::templates, io::BondStrategy::hybrid}) {
        CHECK(read_duplicate_bond(strategy, "ALA N CA DOUB").order() ==
              chargefw::core::BondOrder::SINGLE);
    }
    CHECK(read_duplicate_bond(io::BondStrategy::explicit_bonds, "ALA N CA DOUB").order() ==
          chargefw::core::BondOrder::DOUBLE);
    for (const auto strategy : {io::BondStrategy::explicit_bonds, io::BondStrategy::hybrid}) {
        const auto unquoted = read_duplicate_bond(strategy, "LIG N CA DOUB");
        const auto quoted = read_duplicate_bond(strategy, "LIG 'N' 'CA' 'DOUB'");
        CHECK(quoted.first_atom_index() == unquoted.first_atom_index());
        CHECK(quoted.second_atom_index() == unquoted.second_atom_index());
        CHECK(quoted.order() == unquoted.order());
        CHECK(quoted.order() == chargefw::core::BondOrder::DOUBLE);
    }

    const auto explicit_bond_count = [&](const std::string_view value_order) {
        return read_first(duplicate_input("ALA N CA " + std::string{value_order}),
                          {.bonds = io::BondStrategy::explicit_bonds})
            .bond_count();
    };
    CHECK(read_duplicate_bond(io::BondStrategy::explicit_bonds, "ALA N CA aRoM").order() ==
          chargefw::core::BondOrder::SINGLE);
    for (const auto value_order : {"DELO", "METAL", "1.5", ".", "?", "invalid"}) {
        CHECK(explicit_bond_count(value_order) == 0);
    }

    // The warning comes with the file's bonds, which templates do not read. It lists the aromatic
    // bond by its index in the record, with explicit and hybrid reading.
    for (const auto strategy : {io::BondStrategy::templates, io::BondStrategy::explicit_bonds,
                                io::BondStrategy::hybrid}) {
        CAPTURE(io::to_string(strategy));
        std::istringstream aromatic{duplicate_input("LIG N CA arom")};
        const auto record = io::MmcifReader{aromatic, {}, {.bonds = strategy}}.next();
        REQUIRE(record.has_value());
        const auto warning = std::ranges::find_if(record->import_warnings, [](const auto& issue) {
            return issue.kind == chargefw::io::ImportIssueKind::aromatic_bonds_converted;
        });
        REQUIRE((warning != record->import_warnings.end()) ==
                (strategy != io::BondStrategy::templates));
        if (warning != record->import_warnings.end()) {
            REQUIRE(warning->location.bond_indices.size() == 1);
            const auto& bond = record->molecule.bond(warning->location.bond_indices[0]);
            const auto names =
                std::set<std::string_view>{record->molecule.atom(bond.first_atom_index()).name(),
                                           record->molecule.atom(bond.second_atom_index()).name()};
            CHECK(names == std::set<std::string_view>{"N", "CA"});
        }
    }
}

TEST_CASE("mmCIF input restores source order across residues and models", "[io][mmcif]") {
    std::istringstream input{atom_site_header("order") + R"cif(
HETATM Csite C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 1
HETATM Osite O O1 . LIG A 2 ? 1 0 0 1 20 0 2 LIG A O1 1
HETATM Nsite N N1 . LIG A 1 ? 2 0 0 1 20 0 1 LIG A N1 1
HETATM Csite2 C C1 . LIG A 1 ? 10 0 0 1 20 0 1 LIG A C1 2
HETATM Osite2 O O1 . LIG A 2 ? 11 0 0 1 20 0 2 LIG A O1 2
HETATM Nsite2 N N1 . LIG A 1 ? 12 0 0 1 20 0 1 LIG A N1 2
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
LIG C1 N1 SING
#
)cif"};
    auto reader = io::MmcifReader{input, {}, {.bonds = io::BondStrategy::explicit_bonds}};
    const auto record = reader.next();
    REQUIRE(record.has_value());
    REQUIRE(record->molecule.atom_count() == 3);
    CHECK(record->molecule.atom(0).name() == "C1");
    CHECK(record->molecule.atom(1).name() == "O1");
    CHECK(record->molecule.atom(2).name() == "N1");
    CHECK(record->molecule.conformer(0)[1].x == 1.0);
    CHECK(record->molecule.conformer(1)[0].x == 10.0);
    CHECK(record->molecule.conformer(1)[1].x == 11.0);
    CHECK(record->molecule.conformer(1)[2].x == 12.0);
    REQUIRE(record->molecule.bond_count() == 1);
    CHECK(record->molecule.bond(0).first_atom_index() == 0);
    CHECK(record->molecule.bond(0).second_atom_index() == 2);
    REQUIRE(record->import_metadata.has_value());
    CHECK(record->import_metadata->source_connectivity ==
          chargefw::io::SourceConnectivity::present);
    CHECK(record->import_metadata->atoms[0].id == "Csite");
    CHECK(record->import_metadata->atoms[1].id == "Osite");
    CHECK(record->import_metadata->atoms[2].id == "Nsite");
    REQUIRE(record->import_metadata->components.size() == 2);
    CHECK(record->import_metadata->components[0] ==
          chargefw::io::SourceComponentInstance{"LIG", {0, 2}});
    CHECK(record->import_metadata->components[1] ==
          chargefw::io::SourceComponentInstance{"LIG", {1}});
}

TEST_CASE("mmCIF input reads metal coordination apart from bonds", "[io][mmcif]") {
    // Atoms S1 0, ZN 1, S2 2. The PDB test checks a structure whose atoms the reader reorders.
    const auto atoms = atom_site_header("coordination") + R"cif(
HETATM 1 S S1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A S1 1
HETATM 2 Zn ZN . ZN B 2 ? 1 2 0 1 20 2 2 ZN B ZN 1
HETATM 3 S S2 . LIG A 3 ? 2 0 0 1 20 0 3 LIG A S2 1
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr1_symmetry
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.ptnr2_symmetry
)cif";
    const auto read = [&](const std::string_view rows, const io::BondStrategy strategy) {
        std::istringstream input{atoms + std::string{rows} + "#\n"};
        auto record = io::MmcifReader{input, {}, {.bonds = strategy}}.next();
        REQUIRE(record.has_value());
        return std::move(*record);
    };

    // The same pair given twice, a partner in a symmetry-related copy, and a partner that is not in
    // the file: one coordination bond, in file atom order, and no warning.
    const auto record = read("metalc1 metalc B ZN 2 ZN 1_555 A LIG 3 S2 1_555\n"
                             "metalc2 metalc A LIG 3 S2 1_555 B ZN 2 ZN 1_555\n"
                             "metalc3 metalc B ZN 2 ZN 1_555 A LIG 1 S1 2_555\n"
                             "metalc4 metalc B ZN 2 ZN 1_555 A LIG 3 S9 1_555\n",
                             io::BondStrategy::explicit_bonds);
    REQUIRE(record.molecule.atom_count() == 3);
    CHECK(record.molecule.atom(1).name() == "ZN");
    REQUIRE(record.molecule.coordination_bond_count() == 1);
    CHECK(record.molecule.coordination_bonds()[0] == chargefw::core::CoordinationBond{1, 2});
    CHECK(record.molecule.bond_count() == 0);
    CHECK(record.import_warnings.empty());

    // Only the strategies that read the file's connections read coordination.
    const auto row = std::string_view{"metalc1 metalc B ZN 2 ZN 1_555 A LIG 3 S2 1_555\n"};
    CHECK(read(row, io::BondStrategy::hybrid).molecule.coordination_bond_count() == 1);
    CHECK(read(row, io::BondStrategy::templates).molecule.coordination_bond_count() == 0);
    CHECK(read(row, io::BondStrategy::none).molecule.coordination_bond_count() == 0);

    // A pair that the file also links covalently stays a bond and is not coordination.
    const auto covalent = read("covale1 covale B ZN 2 ZN 1_555 A LIG 1 S1 1_555\n"
                               "metalc1 metalc B ZN 2 ZN 1_555 A LIG 1 S1 1_555\n",
                               io::BondStrategy::explicit_bonds);
    REQUIRE(covalent.molecule.bond_count() == 1);
    CHECK(covalent.molecule.bond(0) == chargefw::core::Bond{1, 0});
    CHECK(covalent.molecule.coordination_bond_count() == 0);
}

TEST_CASE("mmCIF coordination needs a partner that names one selected site", "[io][mmcif]") {
    const auto connection_header = std::string{R"cif(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
)cif"};
    const auto read = [](const std::string& text, const io::StructureOptions& options) {
        std::istringstream input{text};
        auto record = io::MmcifReader{input, {}, options}.next();
        REQUIRE(record.has_value());
        return std::move(*record);
    };

    // Two waters share label chain W and have no label sequence number. A partner named only by
    // label is either of them, so the row gives no coordination; with author numbers it is one.
    const auto waters = atom_site_header("waters") + R"cif(
HETATM 1 Zn ZN . ZN B 1 ? 0 0 0 1 20 2 1 ZN B ZN 1
HETATM 2 O O . HOH W . ? 2 0 0 1 20 0 5 HOH W O 1
HETATM 3 O O . HOH W . ? 0 2 0 1 20 0 6 HOH W O 1
#
)cif";
    const auto label_only =
        read(waters + connection_header + "metalc1 metalc B ZN 1 ZN W HOH . O\n#\n",
             {.bonds = io::BondStrategy::explicit_bonds});
    CHECK(label_only.molecule.coordination_bond_count() == 0);
    CHECK(label_only.import_warnings.empty());
    const auto author = read(waters + R"cif(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_auth_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_auth_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_auth_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
metalc1 metalc B ZN 1 ZN W HOH 6 O
#
)cif",
                             {.bonds = io::BondStrategy::explicit_bonds});
    REQUIRE(author.molecule.coordination_bond_count() == 1);
    CHECK(author.molecule.coordination_bonds()[0] == chargefw::core::CoordinationBond{0, 2});
    // An author sequence number without the author chain is not an author address: gemmi falls
    // back to the label address, which is either water again.
    const auto author_number_only = read(waters + R"cif(loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_auth_seq_id
_struct_conn.ptnr2_label_atom_id
metalc1 metalc B ZN 1 ZN W HOH . 6 O
#
)cif",
                                         {.bonds = io::BondStrategy::explicit_bonds});
    CHECK(author_number_only.molecule.coordination_bond_count() == 0);

    // The reader keeps the first of two alternate sites of O1, the one without a code. A row that
    // names site B means the site that was left out.
    const auto alternates = atom_site_header("alternates") + R"cif(
HETATM 1 Zn ZN . ZN B 1 ? 0 0 0 1 20 2 1 ZN B ZN 1
HETATM 2 O O1 . LIG A 1 ? 2 0 0 0.5 20 0 1 LIG A O1 1
HETATM 3 O O1 B LIG A 1 ? 0 2 0 0.5 20 0 1 LIG A O1 1
#
loop_
_struct_conn.id
_struct_conn.conn_type_id
_struct_conn.ptnr1_label_asym_id
_struct_conn.ptnr1_label_comp_id
_struct_conn.ptnr1_label_seq_id
_struct_conn.ptnr1_label_atom_id
_struct_conn.ptnr2_label_asym_id
_struct_conn.ptnr2_label_comp_id
_struct_conn.ptnr2_label_seq_id
_struct_conn.ptnr2_label_atom_id
_struct_conn.pdbx_ptnr2_label_alt_id
)cif";
    const auto named_b = read(alternates + "metalc1 metalc B ZN 1 ZN A LIG 1 O1 B\n#\n",
                              {.bonds = io::BondStrategy::explicit_bonds});
    REQUIRE(named_b.molecule.atom_count() == 2);
    CHECK(named_b.molecule.coordination_bond_count() == 0);
    const auto unnamed = read(alternates + "metalc1 metalc B ZN 1 ZN A LIG 1 O1 .\n#\n",
                              {.bonds = io::BondStrategy::explicit_bonds});
    CHECK(unnamed.molecule.coordination_bond_count() == 1);

    // A template bond wins under hybrid, and a partner the selection leaves out gives nothing.
    const auto alanine = atom_site_header("alanine") + R"cif(
ATOM 1 N N . ALA A 1 ? 0 0 0 1 20 0 1 ALA A N 1
ATOM 2 C CA . ALA A 1 ? 1.46 0 0 1 20 0 1 ALA A CA 1
HETATM 3 Zn ZN . ZN B 2 ? -2 0 0 1 20 2 2 ZN B ZN 1
#
)cif" + connection_header +
                         "metalc1 metalc B ZN 2 ZN A ALA 1 N\n"
                         "metalc2 metalc A ALA 1 N A ALA 1 CA\n#\n";
    CHECK(read(alanine, {.bonds = io::BondStrategy::explicit_bonds})
              .molecule.coordination_bond_count() == 2);
    const auto hybrid = read(alanine, {.bonds = io::BondStrategy::hybrid});
    REQUIRE(hybrid.molecule.coordination_bond_count() == 1);
    CHECK(hybrid.molecule.coordination_bonds()[0] == chargefw::core::CoordinationBond{2, 0});
    const auto polymers = read(alanine, {.selection = io::RecordSelection::polymers,
                                         .bonds = io::BondStrategy::explicit_bonds});
    REQUIRE(polymers.molecule.atom_count() == 2);
    REQUIRE(polymers.molecule.coordination_bond_count() == 1);
    CHECK(polymers.molecule.coordination_bonds()[0] == chargefw::core::CoordinationBond{0, 1});
}

TEST_CASE("mmCIF input rejects incompatible conformer atom sequences", "[io][mmcif]") {
    const auto incompatible_input = atom_site_header("incompatible") + R"cif(
HETATM 1 C C1 . LIG A 1 ? 0.0 0.0 0.0 1.0 20.0 0 1 LIG A C1 1
HETATM 2 O O1 . LIG A 1 ? 1.0 0.0 0.0 1.0 20.0 0 1 LIG A O1 1
HETATM 3 C C1 . LIG A 1 ? 0.1 0.0 0.0 1.0 20.0 0 1 LIG A C1 2
HETATM 4 O O1 . LIG A 1 ? 1.1 0.0 0.0 1.0 20.0 0 1 LIG B O1 2
#
)cif";
    std::istringstream input{incompatible_input};
    auto reader = io::MmcifReader{input};
    CHECK_THROWS_MATCHES(reader.next(), std::exception,
                         snitch::matchers::with_what_contains{"same selected component instances"});
}

TEST_CASE("mmCIF input gives the kind of refusal and where it is", "[io][mmcif]") {
    const auto refusal = [](const std::string& text) {
        std::istringstream input{text};
        const auto error = chargefw::test::thrown<io::ParseError>([&] {
            auto reader = io::MmcifReader{input, "input.cif"};
            while (reader.next().has_value()) {
            }
        });
        REQUIRE(error.has_value());
        CHECK(error->location().source_name == "input.cif");
        return *error;
    };
    const std::string row{"\nHETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 1"};

    // A syntax error is located by its line, and its reason does not repeat the source.
    const auto syntax = refusal("data_x\n_entry.id 'x\n");
    CHECK(syntax.kind() == io::ParseErrorKind::malformed);
    CHECK(syntax.location().line == 2);
    CHECK_FALSE(syntax.reason().contains("input.cif"));
    // Gemmi words an error found after parsing differently.
    const auto duplicate_tag = refusal("data_x\n_entry.id x\n_entry.id y\n");
    CHECK(duplicate_tag.location().line == 3);
    CHECK_FALSE(duplicate_tag.reason().contains("input.cif"));
    const auto duplicate_block = refusal("data_x\n_entry.id x\ndata_x\n_entry.id y\n");
    CHECK_FALSE(duplicate_block.location().line.has_value());
    CHECK_FALSE(duplicate_block.reason().contains("input.cif"));

    CHECK(refusal("data_x\n_entry.id x\n").kind() == io::ParseErrorKind::no_records);
    CHECK(refusal("# \xe5\x88\x86\n" + atom_site_header("x") + row + "\n").kind() ==
          io::ParseErrorKind::invalid_encoding);

    // An error in a later block names that block.
    const auto duplicate = refusal(atom_site_header("first") + row + "\n#\n" +
                                   atom_site_header("second") + row + row + "\n#\n");
    CHECK(duplicate.kind() == io::ParseErrorKind::malformed);
    CHECK(duplicate.location().record_index == 1);
    CHECK(duplicate.location().record_id == io::PortableId{"second"});

    const auto models = refusal(atom_site_header("x") +
                                "\nHETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 1"
                                "\nHETATM 2 O O1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A O1 2\n#\n");
    CHECK(models.kind() == io::ParseErrorKind::inconsistent_models);

    // A formal charge that would be read as another value is refused, not read.
    // The second does not fit an int either.
    for (const auto* const value : {"-99999", "4294967296", "0.0"}) {
        const auto charge =
            refusal(atom_site_header("x") + "\nHETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 " + value +
                    " 1 LIG A C1 1\n#\n");
        CHECK(charge.kind() == io::ParseErrorKind::malformed);
        CHECK(charge.reason().contains(value));
    }
    CHECK(models.location().record_index == 0);
}

TEST_CASE("mmCIF input rejects non-ASCII text", "[io][mmcif]") {
    std::istringstream input{"# structure\n# \xe5\x88\x86\xe5\xad\x90\n" + atom_site_header("x") +
                             "\nHETATM 1 C C1 . LIG A 1 ? 0 0 0 1 20 0 1 LIG A C1 1\n#\n"};
    const auto error =
        chargefw::test::thrown<io::ParseError>([&] { static_cast<void>(io::MmcifReader{input}); });
    REQUIRE(error.has_value());
    const auto* location = &error->location();
    CHECK(location->line == 2);
    CHECK_FALSE(location->record_index.has_value());
}

TEST_CASE("A component dictionary bonds only the mmCIF residues that the file does not",
          "[io][mmcif][components]") {
    std::istringstream dictionary_text{"chargefw-ccd 1 2026.11.13\n"
                                       "LGD 3 2\n"
                                       "C1 C 0\n"
                                       "O1 O 0\n"
                                       "C2 C 0\n"
                                       "0 2 1\n"
                                       "0 1 2\n"};
    const auto dictionary = std::make_shared<const io::ComponentDictionary>(dictionary_text);
    const auto options =
        io::StructureOptions{.bonds = io::BondStrategy::hybrid, .components = dictionary};
    const auto atoms = atom_site_header("ligand") + R"cif(
HETATM 1 C C1 . LGD A 1 ? 0 0 0 1 20 0 1 LGD A C1 1
HETATM 2 O O1 . LGD A 1 ? 1 0 0 1 20 0 1 LGD A O1 1
HETATM 3 C C2 . LGD A 1 ? 0 1 0 1 20 0 1 LGD A C2 1
)cif";
    const auto bond_rows = std::string{R"cif(loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
)cif"};

    // The dictionary has C1-C2, and C1-O1 as a double bond.
    CHECK(read_first(atoms, options).bond_count() == 2);

    // The file states C1-O1 alone, as a single bond, and the ligand keeps the file's bonds.
    const auto molecule = read_first(atoms + bond_rows + "LGD C1 O1 SING\n", options);
    REQUIRE(molecule.bond_count() == 1);
    CHECK(molecule.bond(0).second_atom_index() == 1);
    CHECK(molecule.bond(0).order() == chargefw::core::BondOrder::SINGLE);

    // A row that gives no bond still describes the ligand.
    CHECK(read_first(atoms + bond_rows + "LGD C1 C9 SING\n", options).bond_count() == 0);
}

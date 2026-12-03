#include "bindings.h"

#include <chargefw/core/atom.h>
#include <chargefw/core/bond.h>
#include <chargefw/core/conformer.h>
#include <chargefw/core/molecule.h>
#include <chargefw/core/periodic_table.h>
#include <chargefw/core/position.h>

#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace nb = nanobind;

namespace chargefw::python {
namespace {

using integer_array_1d =
    nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using integer_array_2d =
    nb::ndarray<const std::int64_t, nb::ndim<2>, nb::c_contig, nb::device::cpu>;
using coordinate_array = nb::ndarray<const double, nb::ndim<3>, nb::c_contig, nb::device::cpu>;

auto checked_int(const std::int64_t value, const std::string_view name) -> int {
    if (value < std::numeric_limits<int>::min() || value > std::numeric_limits<int>::max()) {
        throw std::invalid_argument{std::string{name} + " is outside the native integer range"};
    }
    return static_cast<int>(value);
}

auto checked_index(const std::int64_t value, const std::string_view name) -> std::size_t {
    if (value < 0 || static_cast<std::uint64_t>(value) >
                         static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max())) {
        throw std::invalid_argument{std::string{name} + " is outside the native index range"};
    }
    return static_cast<std::size_t>(value);
}

auto sequence_strings(const nb::sequence& values, const std::size_t expected_size,
                      const std::string_view name) -> std::vector<std::string> {
    if (static_cast<std::size_t>(nb::len(values)) != expected_size) {
        throw std::invalid_argument{std::string{name} + " count does not match the molecule"};
    }
    auto result = std::vector<std::string>{};
    result.reserve(expected_size);
    for (std::size_t index = 0; index < expected_size; ++index) {
        result.push_back(nb::cast<std::string>(values[index]));
    }
    return result;
}

auto make_molecule(const integer_array_1d& atomic_numbers, const integer_array_1d& formal_charges,
                   const integer_array_2d& bonds, const coordinate_array& coordinates,
                   const nb::sequence& atom_names, const nb::sequence& conformer_names,
                   std::string name, const integer_array_2d& coordination_bonds) -> core::Molecule {
    const auto atom_count = static_cast<std::size_t>(atomic_numbers.shape(0));

    if (formal_charges.shape(0) != atomic_numbers.shape(0)) {
        throw std::invalid_argument{"formal charge count must match atomic number count"};
    }
    if (bonds.shape(1) != 3) {
        throw std::invalid_argument{"bonds must have three columns"};
    }
    if (coordination_bonds.shape(1) != 2) {
        throw std::invalid_argument{"coordination bonds must have two columns"};
    }
    if (coordinates.shape(1) != atom_count || coordinates.shape(2) != 3) {
        throw std::invalid_argument{"coordinate shape does not match the molecule"};
    }

    const auto conformer_count = static_cast<std::size_t>(coordinates.shape(0));
    auto native_atom_names = sequence_strings(atom_names, atom_count, "atom name");
    auto native_conformer_names =
        sequence_strings(conformer_names, conformer_count, "conformer name");
    nb::gil_scoped_release release;

    std::vector<core::Atom> atoms;
    atoms.reserve(atom_count);
    for (std::size_t index = 0; index < atom_count; ++index) {
        atoms.emplace_back(checked_int(atomic_numbers.data()[index], "atomic number"),
                           checked_int(formal_charges.data()[index], "formal charge"),
                           std::move(native_atom_names[index]));
    }

    const auto bond_count = static_cast<std::size_t>(bonds.shape(0));
    std::vector<core::Bond> native_bonds;
    native_bonds.reserve(bond_count);
    for (std::size_t index = 0; index < bond_count; ++index) {
        const auto offset = index * 3;
        native_bonds.emplace_back(
            checked_index(bonds.data()[offset], "first bond atom index"),
            checked_index(bonds.data()[offset + 1], "second bond atom index"),
            core::bond_order_from_value(checked_int(bonds.data()[offset + 2], "bond order")));
    }

    const auto coordination_count = static_cast<std::size_t>(coordination_bonds.shape(0));
    std::vector<core::CoordinationBond> native_coordination;
    native_coordination.reserve(coordination_count);
    for (std::size_t index = 0; index < coordination_count; ++index) {
        const auto offset = index * 2;
        native_coordination.emplace_back(
            checked_index(coordination_bonds.data()[offset], "first coordination atom index"),
            checked_index(coordination_bonds.data()[offset + 1], "second coordination atom index"));
    }

    std::vector<core::Conformer> conformers;
    conformers.reserve(conformer_count);
    for (std::size_t conformer_index = 0; conformer_index < conformer_count; ++conformer_index) {
        std::vector<core::Position> positions;
        positions.reserve(atom_count);
        for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
            const auto offset = (conformer_index * atom_count + atom_index) * 3;
            positions.push_back(core::Position{
                .x = coordinates.data()[offset],
                .y = coordinates.data()[offset + 1],
                .z = coordinates.data()[offset + 2],
            });
        }
        conformers.emplace_back(std::move(positions),
                                std::move(native_conformer_names[conformer_index]));
    }

    return core::Molecule{std::move(atoms), std::move(native_bonds), std::move(conformers),
                          std::move(name), std::move(native_coordination)};
}

// Groups above 18 place f-block elements in an extended layout; Python reports them without a
// group.
constexpr auto last_main_group = 18;

auto element_payloads() -> nb::list {
    auto result = nb::list{};
    for (const auto& element : core::periodic_table().elements()) {
        auto payload = nb::dict{};
        payload["atomic_number"] = element.atomic_number;
        payload["symbol"] = std::string{element.symbol};
        payload["name"] = std::string{element.name};
        payload["period"] = element.period;
        payload["group"] = element.group <= last_main_group ? nb::cast(element.group) : nb::none();
        result.append(std::move(payload));
    }
    return result;
}

} // namespace

void bind_core(nb::module_& module) {
    [[maybe_unused]] auto native_molecule = nb::class_<core::Molecule>(module, "_NativeMolecule");
    module.def("_make_molecule", &make_molecule, nb::arg("atomic_numbers"),
               nb::arg("formal_charges"), nb::arg("bonds"), nb::arg("coordinates"),
               nb::arg("atom_names"), nb::arg("conformer_names"), nb::arg("name"),
               nb::arg("coordination_bonds"));
    module.def("_elements", &element_payloads);
}

} // namespace chargefw::python

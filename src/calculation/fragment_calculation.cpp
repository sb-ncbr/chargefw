#include "calculation/fragment_calculation.h"
#include "calculation/parallel_for.h"

#include "features/topology_helpers.h"
#include "methods/coordination_links.h"
#include "methods/method_call.h"
#include "methods/reference_charges.h"

#include <chargefw/core/molecule.h>
#include <chargefw/features/conformer_features.h>
#include <chargefw/features/prepared_molecule.h>
#include <chargefw/parameters/models/parameter_view.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <new>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace chargefw::calculation::detail {
namespace {

// Neumaier summation: whole-target totals add millions of charges to large running sums, and
// naive accumulation error would otherwise remain in the conserved charge.
class CompensatedSum {
  public:
    auto add(const double value) noexcept -> void {
        const auto next = sum_ + value;
        compensation_ +=
            std::abs(sum_) >= std::abs(value) ? (sum_ - next) + value : (value - next) + sum_;
        sum_ = next;
    }

    [[nodiscard]] auto value() const noexcept -> double {
        return sum_ + compensation_;
    }

  private:
    double sum_ = 0.0;
    double compensation_ = 0.0;
};

// The fragment around `center` and the atoms that keep their charges from it.
struct FragmentTask {
    std::size_t center;
    std::vector<std::size_t> kept;
};

// Every atom is kept from exactly one fragment. Cutoff: each atom from its own. Cover: going
// through the atoms in order, one that no fragment keeps yet becomes the next center, which keeps
// the atoms around it that no fragment keeps yet.
[[nodiscard]] auto fragment_tasks(const ExecutionMode mode, const std::size_t atom_count,
                                  const features::SpatialFragmentBuilder& fragments)
    -> std::vector<FragmentTask> {
    auto tasks = std::vector<FragmentTask>{};
    auto taken = std::vector<bool>(atom_count, false);
    for (std::size_t center = 0; center < atom_count; ++center) {
        if (taken[center]) {
            continue;
        }
        auto& task = tasks.emplace_back(FragmentTask{.center = center, .kept = {}});
        if (mode == ExecutionMode::cutoff) {
            task.kept = {center};
            continue;
        }
        for (const auto atom : fragments.atom_indices_within(center, cover_retained_radius)) {
            if (!taken[atom]) {
                taken[atom] = true;
                task.kept.push_back(atom);
            }
        }
    }
    return tasks;
}

auto conserve(const WholeMoleculeCharges& whole, std::vector<double>& values) -> void {
    for (const auto& group : whole.groups) {
        auto reference_total = CompensatedSum{};
        auto calculated_total = CompensatedSum{};
        for (const auto atom : group) {
            reference_total.add(whole.references[atom]);
            calculated_total.add(values[atom]);
        }
        const auto delta = (reference_total.value() - calculated_total.value()) /
                           static_cast<double>(group.size());
        for (const auto atom : group) {
            values[atom] += delta;
        }
    }
}

} // namespace

auto whole_molecule_charges(const methods::Method& method, const methods::CalculationInput& input)
    -> WholeMoleculeCharges {
    const auto& molecule = input.molecule();
    const auto atom_count = molecule.atom_count();
    if (atom_count == 0) {
        return {};
    }
    const auto requirements = method.requirements();
    // The bonded parts are those of full execution: joined by the bonds and by the coordination
    // bonds that the parameter set matched.
    const auto links =
        requirements.requires_parameters() && requirements.supports_coordination_bonds
            ? methods::detail::matched_coordination_bonds(molecule,
                                                          input.parameters().classification())
            : std::vector<core::CoordinationBond>{};
    auto result = WholeMoleculeCharges{};
    switch (requirements.resources.reduced_charge_policy) {
    case methods::ReducedChargePolicy::uniform_target_global:
        result.references.assign(atom_count,
                                 input.target_charge() / static_cast<double>(atom_count));
        result.groups.emplace_back(atom_count);
        std::iota(result.groups.front().begin(), result.groups.front().end(), std::size_t{0});
        return result;
    case methods::ReducedChargePolicy::zero_components:
        result.references.assign(atom_count, 0.0);
        break;
    case methods::ReducedChargePolicy::formal_charge_components:
        result.references.reserve(atom_count);
        for (std::size_t atom = 0; atom < atom_count; ++atom) {
            result.references.push_back(molecule.atom(atom).formal_charge());
        }
        break;
    case methods::ReducedChargePolicy::parameterized_charge_components:
        result.references = methods::detail::component_normalized_charges(
            molecule, input.topology(), input.parameters().atom("q0"), input.target_charge(),
            links);
        // Finite values can overflow in their sums; that fails the whole molecule, before any
        // fragment. A fragment checks its own sum.
        if (!std::ranges::all_of(result.references,
                                 [](const double q) { return std::isfinite(q); })) {
            throw methods::detail::non_finite_charges_failure();
        }
        break;
    case methods::ReducedChargePolicy::unsupported:
        throw std::logic_error{"method '" + std::string{method.id()} +
                               "' has no reference charges for fragments"};
    }
    result.groups = features::connected_components(input.topology(), links);
    return result;
}

auto fragment_classification(const parameters::ParameterClassification& whole,
                             const features::SpatialFragment& fragment)
    -> parameters::ParameterClassification {
    // Each part is empty when the whole's is, as in the classifier.
    const auto select = [](const auto& part, const std::span<const std::size_t> source_indices) {
        const auto entries = part.parameter_entry_indices();
        auto selected = std::vector<typename decltype(entries)::value_type>{};
        if (!entries.empty()) {
            selected.reserve(source_indices.size());
            for (const auto index : source_indices) {
                selected.push_back(entries[index]);
            }
        }
        return selected;
    };
    auto coordination =
        select(whole.coordination(), fragment.local_to_source_coordination_indices());
    if (std::ranges::none_of(coordination, [](const auto& entry) { return entry.has_value(); })) {
        coordination.clear();
    }
    return parameters::ParameterClassification{
        parameters::AtomParameterClassification{
            select(whole.atom(), fragment.local_to_source_atom_indices())},
        parameters::BondParameterClassification{
            select(whole.bond(), fragment.local_to_source_bond_indices())},
        parameters::CoordinationParameterClassification{std::move(coordination)}};
}

auto calculate_fragment(const methods::Method& method, const methods::CalculationInput& whole,
                        const std::vector<double>& references,
                        const features::SpatialFragment& fragment) -> charges::AtomicCharges {
    auto fragment_references = std::vector<double>{};
    fragment_references.reserve(fragment.molecule().atom_count());
    auto target_charge = 0.0;
    for (const auto atom : fragment.local_to_source_atom_indices()) {
        fragment_references.push_back(references[atom]);
        target_charge += references[atom];
    }
    if (!std::isfinite(target_charge)) {
        throw methods::detail::non_finite_charges_failure();
    }

    const features::PreparedMolecule prepared{fragment.molecule()};
    const features::ConformerFeatures geometry{fragment.molecule(), 0};
    auto classification = parameters::ParameterClassification{};
    auto parameters = std::optional<parameters::ParameterView>{};
    if (method.requires_parameters()) {
        classification = fragment_classification(whole.parameters().classification(), fragment);
        parameters.emplace(whole.parameters().parameter_set(), classification);
    }
    return methods::detail::calculate_charges(
        method, methods::CalculationInput{prepared, whole.method_options(), target_charge,
                                          &geometry, parameters ? &*parameters : nullptr,
                                          whole.fixed_sources(), fragment_references});
}

auto calculate_by_fragments(const methods::Method& method, const methods::CalculationInput& input,
                            const ExecutionPolicy& policy, const std::size_t max_threads,
                            const ProgressContext& progress) -> charges::AtomicCharges {
    const auto whole = whole_molecule_charges(method, input);
    const features::SpatialFragmentBuilder fragments{input.prepared_molecule(), input.geometry()};
    const auto tasks = fragment_tasks(policy.mode(), input.molecule().atom_count(), fragments);

    auto values = std::vector<double>(input.molecule().atom_count());
    progress_for_indexed(tasks.size(), max_threads, progress, [&](const std::size_t index) {
        const auto& task = tasks[index];
        try {
            const auto fragment = fragments.build(task.center, policy.radius().value());
            const auto charges = calculate_fragment(method, input, whole.references, fragment);
            const auto atoms = fragment.local_to_source_atom_indices();
            for (const auto atom : task.kept) {
                const auto local = std::ranges::lower_bound(atoms, atom) - atoms.begin();
                values[atom] = charges.at(static_cast<std::size_t>(local));
            }
        } catch (const methods::MethodFailure& error) {
            throw FragmentFailure{error, task.center};
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            throw FragmentError{std::logic_error{error.what()}, task.center};
        }
    });
    conserve(whole, values);
    try {
        return charges::AtomicCharges{std::move(values)};
    } catch (const charges::NonFiniteCharges&) {
        throw methods::detail::non_finite_charges_failure();
    }
}

} // namespace chargefw::calculation::detail

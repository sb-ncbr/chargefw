#pragma once

#include <chargefw/calculation/execution_policy.h>
#include <chargefw/charges/atomic_charges.h>
#include <chargefw/features/spatial_fragment.h>
#include <chargefw/methods/calculation_input.h>
#include <chargefw/methods/method.h>
#include <chargefw/methods/method_failure.h>
#include <chargefw/parameters/classification/parameter_classification.h>

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace chargefw::calculation::detail {

struct ProgressContext;

// Atoms within this radius (Å) of a cover fragment's center keep their charges from it, so every
// fragment must contain them.
inline constexpr double cover_retained_radius = 3.0;
static_assert(cover_retained_radius <= minimum_reduced_radius);

// An exception in the fragment around an atom of the input's molecule.
template <typename Exception> class InFragment : public Exception {
  public:
    InFragment(const Exception& error, const std::size_t atom_index)
        : Exception{error}, atom_index_{atom_index} {}

    [[nodiscard]] auto atom_index() const noexcept -> std::size_t {
        return atom_index_;
    }

  private:
    std::size_t atom_index_;
};
using FragmentFailure = InFragment<methods::MethodFailure>;
// Anything but a method failure is an error in ChargeFW.
using FragmentError = InFragment<std::logic_error>;

// What a calculation by fragments keeps from the whole molecule.
struct WholeMoleculeCharges {
    // Each fragment gets the sum of its atoms' reference charges as its total charge.
    std::vector<double> references;
    // The final charges of each group add up to the group's reference charges.
    std::vector<std::vector<std::size_t>> groups;
};

[[nodiscard]] auto whole_molecule_charges(const methods::Method& method,
                                          const methods::CalculationInput& input)
    -> WholeMoleculeCharges;

// The entries matched to the atoms and bonds of a fragment, without classifying it anew.
[[nodiscard]] auto fragment_classification(const parameters::ParameterClassification& whole,
                                           const features::SpatialFragment& fragment)
    -> parameters::ParameterClassification;

// The charges of one fragment's atoms, with the options, parameters, and fixed sources of `whole`.
[[nodiscard]] auto
calculate_fragment(const methods::Method& method, const methods::CalculationInput& whole,
                   const std::vector<double>& references, const features::SpatialFragment& fragment)
    -> charges::AtomicCharges;

// Approximates method.calculate(input) from overlapping fragments, by cutoff or cover. It takes and
// returns what the method does, so everything around it, such as fixed ions, targets, and reports,
// is the same for both. Runs fragments on `max_threads` threads.
// Throws FragmentFailure and FragmentError; std::bad_alloc passes unchanged.
[[nodiscard]] auto calculate_by_fragments(const methods::Method& method,
                                          const methods::CalculationInput& input,
                                          const ExecutionPolicy& policy, std::size_t max_threads,
                                          const ProgressContext& progress)
    -> charges::AtomicCharges;

} // namespace chargefw::calculation::detail

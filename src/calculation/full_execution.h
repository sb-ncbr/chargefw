#pragma once

#include "calculation/fixed_ion_partition.h"
#include "methods/method_applicability.h"

#include <chargefw/calculation/observer.h>
#include <chargefw/charges/charge_set.h>
#include <chargefw/features/prepared_molecule_collection.h>

#include <cstddef>

namespace chargefw::calculation {

[[nodiscard]] auto calculate_full_charges(const methods::ApplicableMethod& selected,
                                          const features::PreparedMoleculeCollection& molecules,
                                          std::size_t max_threads,
                                          const CalculationObserver& observer,
                                          const detail::FixedIonPartition& fixed_ions = {})
    -> charges::ChargeSet;

} // namespace chargefw::calculation

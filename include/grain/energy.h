#pragma once

#include <common/data.h>
#include <common/timerange.h>

namespace sand::grain {

  struct deposited_energy {
    reco::timerange range;
    double energy;

    double t() const { return range.best(); }
  };

} // namespace sand::grain

SAND_DATA_COLLECTION(sand::grain, deposited_energy, deposited_energies)
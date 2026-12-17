#pragma once

#include <ecal/hit.h>

namespace sand::ecal::clustering_utilities {

  /// Recompute observables from the member cells and clear any previous fit.
  /// Call after changing h.cells and before running a new fit.
  /// The source digit window and detector topology are preserved.
  void calculate_quantities(hit& h);

} // namespace sand::ecal::clustering_utilities

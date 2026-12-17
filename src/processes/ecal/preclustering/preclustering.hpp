#pragma once

#include <common/version.h>

#include <ufw/process.hpp>

namespace sand::ecal {

  /// Builds ECAL preclusters using geometry neighbours within each digit window.
  ///
  /// Requirements: `reco_cells` (sand::ecal::reco_cells), `timeranges` (sand::reco::timeranges).
  /// Product: `hits` (sand::ecal::ecal_hits).
  /// Bind `hits` to the public id `ecal_hits_store`, so ECAL hit keys resolve against that store.
  ///
  /// Use the ordered, disjoint windows from cell_pair_builder. Both digit TDCs must
  /// belong to the same window; reconstructed times determine cluster observables.
  /// Output hits are stored once in the shared ECAL store.
  /// Each hit retains its source digit_window. Preclustering initializes the store before downstream records use it.
  ///
  /// Accept complete, unambiguous reco_cells with E > 0; exclude originally incomplete
  /// pairs. Geometry neighbours define connectivity, including diagonals and links
  /// across modules, without additional position or pairwise time cuts.
  /// Recovery, splitting, merging and fitting are separate stages.
  ///
  /// | Parameter | Default | Description |
  /// |-----------|---------|-------------|
  /// | print_output | false | Log cluster membership and reconstructed properties. |
  class preclustering : public ufw::process {
   public:
    preclustering();

    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    bool m_print_output = false;
  };

} // namespace sand::ecal

UFW_REGISTER_PROCESS(sand::ecal::preclustering)

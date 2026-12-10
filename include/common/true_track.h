#pragma once

#include <common/data.h>
#include <common/sand.h>
#include <common/timerange.h>
#include <cmath>
#include <numeric>
#include <type_traits>
#include <vector>

namespace sand {

  /// @brief Key of a true hit (EDEPHit) of the grain.
  struct grain_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /// @brief Key of a true hit (EDEPHit) of the tracker.
  struct tracker_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /// @brief Key of a true hit (EDEPHit) of the ecal.
  struct ecal_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /**
   * \class sand::true_track
   *
   * \brief Monte Carlo truth of a primary particle, with the structure of \p sand::reco::track
   *
   * The true_track class represents a true track with the same internal representation as \p sand::reco::track:
   * a set of typed keys into the true hits of each subdetector (one vector per subdetector) and a list of
   * \p sand::true_track::segments, plus the true quantities of the particle.
   * The track is composed of an ordered sequence of segments, each implicitly beginning at the end of the previous.
   * The first segment starts from begin()
   */
  class true_track {
   public:
    struct segment {
      dir_3d ds;          //< segment [mm]
      double sigma_xs;    //< one sigma uncertainty radius around ds [mm]
      dir_3d q_r;         //< charge-curvature [e/mm]
      double dE;          //< visible energy [MeV]
      reco::timerange dT; //< time span of the segment [ns]

      mom_3d p;            //< true momentum at the end of the segment [MeV]
      int process    = -1; //< Geant4 process type at the end of the segment
      int subprocess = -1; //< Geant4 process subtype at the end of the segment
    };

    true_track() = default;

    explicit true_track(const vec_4d& begin) : m_begin(begin), m_end(begin) {}

    vec_4d begin() const { return m_begin; }

    vec_4d end() const { return m_end; }

    /// @brief Read-only access to the keys of the grain true hits, in stored (push) order.
    const std::vector<grain_truth_index>& grain_hits() const { return m_grain_hits; }

    /// @brief Read-only access to the keys of the tracker true hits, in stored (push) order.
    const std::vector<tracker_truth_index>& tracker_hits() const { return m_tracker_hits; }

    /// @brief Read-only access to the keys of the ecal true hits, in stored (push) order.
    const std::vector<ecal_truth_index>& ecal_hits() const { return m_ecal_hits; }

    /**
     * Iterate over the true hits of the track as if they were a single container of
     * \p EDEPHit: each key is resolved through the \p sand::edep_reader of the context and
     * the hit is passed to \p f.
     * The order in which the subdetectors are visited is unspecified.
     */
    template <typename Fn>
    void for_each_hit(Fn&& f) const {
      for (const auto& i : m_grain_hits)
        f(*i);
      for (const auto& i : m_tracker_hits)
        f(*i);
      for (const auto& i : m_ecal_hits)
        f(*i);
    }

    template <typename Acc, typename Fn>
    Acc accumulate_on_hits(Fn&& f, const Acc& init) const {
      Acc acc = init;
      for_each_hit([&](const EDEPHit& h) { acc = f(acc, h); });
      return acc;
    }

    template <typename Fn, typename T = std::invoke_result_t<Fn, const segment&>>
    T accumulate_on_segments(Fn&& f, const T& init = T()) const {
      return std::accumulate(m_segments.begin(), m_segments.end(), init, std::forward<Fn>(f));
    }

    double length() const {
      return accumulate_on_segments([](double a, const segment& b) { return a + std::sqrt(b.ds.Mag2()); }, 0.0);
    }

    void push(const grain_truth_index& i) { m_grain_hits.push_back(i); }

    void push(const tracker_truth_index& i) { m_tracker_hits.push_back(i); }

    void push(const ecal_truth_index& i) { m_ecal_hits.push_back(i); }

    void push(const segment& s) {
      m_segments.push_back(s);
      m_end += sand::vec_4d(s.ds.x(), s.ds.y(), s.ds.z(), s.dT.span());
    }

    void set_track_id(int track_id) { m_track_id = track_id; }

    void set_pdg(int pdg) { m_pdg = pdg; }

    void set_p_start(const mom_4d& p_start) { m_p_start = p_start; }

    void set_p_end(const mom_4d& p_end) { m_p_end = p_end; }

    void set_n_tracker_segments(int n) { m_n_tracker_segments = n; }

    void set_n_tracker_hits(int n) { m_n_tracker_hits = n; }

    void set_n_layers(int n) { m_n_layers = n; }

    void set_n_modules(int n) { m_n_modules = n; }

    void set_dE(double dE) { m_dE = dE; }

    void set_dE_primaries(double dE_primaries) { m_dE_primaries = dE_primaries; }

   private:
    std::vector<grain_truth_index> m_grain_hits;
    std::vector<tracker_truth_index> m_tracker_hits;
    std::vector<ecal_truth_index> m_ecal_hits;
    std::vector<segment> m_segments;
    vec_4d m_begin;
    vec_4d m_end;

    int m_track_id = -1; //< Geant4 track id
    int m_pdg      = 0;  //< PDG code, signed

    mom_4d m_p_start; //< 4-momentum at the vertex [MeV]
    mom_4d m_p_end;   //< 4-momentum at the last trajectory point [MeV]

    int m_n_tracker_segments = 0; //< tracker hit segments of the primary and its descendants
    int m_n_tracker_hits     = 0; //< tracker hits of the primary itself
    int m_n_layers           = 0; //< distinct tracker layers hit
    int m_n_modules          = 0; //< distinct tracker modules hit

    double m_dE           = 0; //< energy deposited by the primary and its descendants [MeV]
    double m_dE_primaries = 0; //< energy deposited by the primary itself [MeV]
  };

} // namespace sand

UFW_DECLARE_UNMANAGED_DATA(sand::grain_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::tracker_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::ecal_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::true_track::segment)
SAND_DATA_COLLECTION(sand, true_track, true_tracks)

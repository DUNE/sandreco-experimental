#pragma once

#include <common/data.h>
#include <common/sand.h>
#include <common/timerange.h>

#include <cmath>
#include <limits>
#include <numeric>
#include <type_traits>
#include <vector>

namespace sand::mc {

  /**
   * \brief Region of SAND that contains a point, for active and passive volumes.
   *
   * Same codes as the `region` branch of `sand tree` (sand-analyses, `src/produce/tree.h`). The region of a point is
   * the one of the innermost volume, along its geometry path, that is a region root (table in true_track_filler).
   * kTracker, kEcal, kGrain and kPlanes are active volumes (they have hits); the others are passive (trajectory
   * points only). Not to be confused with sand::geo_id::region_t (ECAL barrel or endcap).
   */
  enum region_t {
    kTracker  = 0, ///< SANDtracker_PV (drift) or STTtracker_PV (STT): gas, wires, targets, frames
    kEcal     = 1, ///< kloe_calo_volume_PV: barrel and endcap modules
    kGrain    = 2, ///< GRAIN_lv_PV: LAr and its vessels
    kYoke     = 3, ///< KLOEYoke* volumes (iron)
    kMagnet   = 4, ///< KLOESolenoid* volumes: coil and cryostat
    kOther    = 5, ///< no region root on the path, e.g. the world outside the rock
    kRock     = 6, ///< rockBox_lv_PV
    kHall     = 7, ///< volDetEnclosure_PV (air of the hall)
    kPlanes   = 8, ///< tagger and catcher planes (absent in the sandreco geometries)
    kSandAir  = 9, ///< air of SAND outside the detectors: volSAND_PV, MagIntVol_volume_PV, sand_inner_volume_PV
    kNRegions = 10
  };

  /// \brief Key of a true hit (EDEPHit) of GRAIN.
  struct grain_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /// \brief Key of a true hit (EDEPHit) of the tracker (STT or drift chambers).
  struct tracker_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /// \brief Key of a true hit (EDEPHit) of the ECAL.
  struct ecal_truth_index : truth_index {
    using truth_index::truth_index;
  };

  /**
   * \class sand::mc::true_track
   *
   * \brief Monte Carlo truth of one primary particle, with the structure of sand::reco::track.
   *
   * The geometric part has the same interface as sand::reco::track: begin(), end(), a list of segments filled with
   * push(const segment&), one vector of typed hit keys per subdetector filled with push(key), length(),
   * for_each_hit(), accumulate_on_hits() and accumulate_on_segments(). It stays private, so that end() is always
   * begin() plus the sum of the segments.
   *
   * The true quantities of the particle are public members, as in sand::grain::photon: they are written directly and
   * read in ROOT as simple branches (`true_tracks.pdg`, `true_tracks.dE_vis`, ...). Segments and hit keys are read with
   * a loop over the vectors of each track.
   *
   * A hit key is the id of the hit in the edep-sim event. It is resolved to the EDEPHit (`*key`) through the
   * sand::edep_reader of the current context, so only inside a ufw job: in a ROOT file it is a plain number.
   *
   * Each segment lies in one region of SAND (region_t). The filler cuts the straight line between two trajectory
   * points where it crosses from one region to another; at a cut the time and the momentum are interpolated linearly
   * and the Geant4 process is -1, because there is no trajectory point there. Segments exist in all the regions,
   * passive ones included: a loop over the segments of one region selects them by segment::region,
   * length(region_t) is the length inside one region, and first_entry(region_t) and last_exit(region_t) give the
   * position, time and momentum where the track first enters and last leaves it. A crossing is exact when it is a
   * trajectory point (e.g. a boundary point saved by edep-sim with /edep/db/set/trajectoryBoundary), interpolated
   * when it is a cut between two trajectory points.
   *
   * Hits exist only in the sensitive volumes, where edep-sim records them. In SAND these are the tracker (DriftVolume
   * or Straw), the active slabs of the ECAL (EMCalSci) and the LAr of GRAIN (LArHit). Each of the three detectors has
   * the same set of members, named n_<detector>_... and dE_vis_<detector>_...: the hit segments of the family, the
   * hits of the particle itself whose layer is found in the geometry, the distinct layers and modules among them (not
   * for GRAIN, one volume of LAr), and the visible energy of the particle itself (_primary) and of its descendants
   * (_secondary). dE_vis is the visible energy of the family in all the sensitive volumes of the geometry: the sum of
   * the energy deposits (EDEPHit::GetEnergyDeposit), with no quenching; the passive material (e.g. the lead of the
   * ECAL) records nothing. It also counts the sensitive volumes outside SAND, e.g. those of the MPD in the hall of the
   * DRIFT geometries (BarrelECal_vol, EndcapECal_vol, MuID_vol), reached by particles that leave SAND: so dE_vis can
   * be larger than the sum of the six dE_vis_<detector>_... members. A
   * hit with several contributors counts whole for Contrib[0], the contributor with the smallest track id: when the
   * particle and one of its descendants share a hit, the hit is the particle's.
   *
   * Units: mm, ns, MeV. A floating point value that is not defined is NaN. The uncertainties are 0: a Monte Carlo
   * trajectory is exact.
   */
  class true_track {
   public:
    /// \brief Step between two consecutive trajectory points: the reco::track::segment members plus the true ones.
    struct segment {
      dir_3d ds;           ///< Displacement from the previous point [mm]
      double sigma_xs = 0; ///< One sigma uncertainty radius around ds: 0, a true trajectory is exact [mm]
      dir_3d q_r;          ///< Charge-curvature (not filled for a true trajectory) [e/mm]
      double dE;           ///< Visible energy (not filled for a true trajectory) [MeV]
      reco::timerange dT;  ///< Time interval of the segment: earliest = start, latest = end [ns]

      mom_3d p_start;           ///< True momentum at the start of the segment [MeV]
      mom_3d p;                 ///< True momentum at the end of the segment [MeV]
      int process     = -1;     ///< Geant4 process type at the end of the segment; -1 at a cut on a region boundary
      int subprocess  = -1;     ///< Geant4 process subtype at the end of the segment; -1 at a cut on a region boundary
      region_t region = kOther; ///< Region of SAND in which the whole segment lies
    };

    /// \brief Point where the track enters or leaves a region of SAND.
    struct crossing {
      vec_4d position;           ///< Position [mm] and time [ns] at the crossing
      mom_3d p;                  ///< True momentum at the crossing [MeV]
      bool interpolated = false; ///< true: cut between two trajectory points; false: a trajectory point
    };

    /// Default constructor required by ROOT
    true_track() = default;

    /// Track starting at \p begin, with no segments yet: end() == begin()
    explicit true_track(const vec_4d& begin) : m_begin(begin), m_end(begin) {}

    /// First trajectory point: the vertex position [mm] and time [ns]
    vec_4d begin() const { return m_begin; }

    /// Last trajectory point: begin() plus the sum of the segments [mm, ns]
    vec_4d end() const { return m_end; }

    /// Keys of the GRAIN true hits of the particle itself, in push order
    const std::vector<grain_truth_index>& grain_hits() const { return m_grain_hits; }

    /// Keys of the tracker true hits of the particle itself, in push order
    const std::vector<tracker_truth_index>& tracker_hits() const { return m_tracker_hits; }

    /// Keys of the ECAL true hits of the particle itself, in push order
    const std::vector<ecal_truth_index>& ecal_hits() const { return m_ecal_hits; }

    /// Segments of the track, in step order
    const std::vector<segment>& segments() const { return m_segments; }

    /**
     * Calls \p f on every true hit of the track, as if the three vectors were one container of EDEPHit.
     * Each key is resolved through the sand::edep_reader of the current context. The order of the subdetectors is
     * unspecified.
     */
    template <typename Fn>
    void for_each_hit(Fn&& f) const {
      for (const auto& i : m_grain_hits) {
        f(*i);
      }
      for (const auto& i : m_tracker_hits) {
        f(*i);
      }
      for (const auto& i : m_ecal_hits) {
        f(*i);
      }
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

    /// Length of the trajectory: sum of |ds| over the segments [mm]
    double length() const {
      return accumulate_on_segments([](double a, const segment& b) { return a + std::sqrt(b.ds.Mag2()); }, 0.0);
    }

    /// Length of the trajectory inside region \p r: sum of |ds| over the segments of that region [mm]
    double length(region_t r) const {
      return accumulate_on_segments(
          [r](double a, const segment& b) { return b.region == r ? a + std::sqrt(b.ds.Mag2()) : a; }, 0.0);
    }

    /**
     * First entry into region \p r: position, time and momentum at the start of the first segment of that region.
     * It is the vertex, begin(), if the track starts inside \p r; all NaN if the track never enters \p r.
     */
    crossing first_entry(region_t r) const {
      vec_4d position = m_begin;
      for (std::size_t i = 0; i < m_segments.size(); ++i) {
        const segment& s = m_segments[i];
        if (s.region == r) {
          // the start of a segment is the end of the previous one: a cut if that one has no trajectory point
          const bool interpolated = i > 0 && m_segments[i - 1].process == -1;
          return {position, s.p_start, interpolated};
        }
        position += vec_4d(s.ds.x(), s.ds.y(), s.ds.z(), s.dT.span());
      }
      return undefined_crossing();
    }

    /**
     * Last exit from region \p r: position, time and momentum at the end of the last segment of that region.
     * It is end() if the track ends inside \p r; all NaN if the track never enters \p r.
     */
    crossing last_exit(region_t r) const {
      crossing result = undefined_crossing();
      vec_4d position = m_begin;
      for (const segment& s : m_segments) {
        // the same sum as push(), so that the exit from the last region is exactly end()
        position += vec_4d(s.ds.x(), s.ds.y(), s.ds.z(), s.dT.span());
        if (s.region == r) {
          result = {position, s.p, s.process == -1};
        }
      }
      return result;
    }

    void push(const grain_truth_index& i) { m_grain_hits.push_back(i); }

    void push(const tracker_truth_index& i) { m_tracker_hits.push_back(i); }

    void push(const ecal_truth_index& i) { m_ecal_hits.push_back(i); }

    /// Appends \p s and moves end() by its displacement and time span
    void push(const segment& s) {
      m_segments.push_back(s);
      m_end += sand::vec_4d(s.ds.x(), s.ds.y(), s.ds.z(), s.dT.span());
    }

    int track_id = -1; ///< Geant4 track id
    int pdg      = 0;  ///< PDG code, signed

    mom_4d p_start; ///< 4-momentum at the vertex [MeV]
    mom_4d p_end;   ///< 4-momentum at the last trajectory point, with the mass of the primary [MeV]

    double dE_vis = 0; ///< Visible energy of the particle and its descendants, all sensitive detectors [MeV]

    int n_tracker_segments          = 0; ///< Tracker hit segments of the particle and of all its descendants
    int n_tracker_hits              = 0; ///< Tracker hits of the particle itself that lie in a tracker layer (view)
    int n_tracker_layers            = 0; ///< Distinct tracker layers (views) among those hits
    int n_tracker_modules           = 0; ///< Distinct tracker modules (stations) among those hits
    double dE_vis_tracker_primary   = 0; ///< Visible energy in the tracker, particle itself [MeV]
    double dE_vis_tracker_secondary = 0; ///< Visible energy in the tracker, descendants of the particle [MeV]

    int n_ecal_segments          = 0; ///< ECAL hit segments of the particle and of all its descendants
    int n_ecal_hits              = 0; ///< ECAL hits of the particle itself that lie in an ECAL plane (active slab)
    int n_ecal_layers            = 0; ///< Distinct ECAL planes among those hits (module and plane of sand::geo_id)
    int n_ecal_modules           = 0; ///< Distinct ECAL modules (barrel or endcap) among those hits
    double dE_vis_ecal_primary   = 0; ///< Visible energy in the ECAL, particle itself [MeV]
    double dE_vis_ecal_secondary = 0; ///< Visible energy in the ECAL, descendants of the particle [MeV]

    int n_grain_segments          = 0; ///< GRAIN hit segments of the particle and of all its descendants
    int n_grain_hits              = 0; ///< GRAIN hits of the particle itself (GRAIN has no layers or modules)
    double dE_vis_grain_primary   = 0; ///< Visible energy in GRAIN, particle itself [MeV]
    double dE_vis_grain_secondary = 0; ///< Visible energy in GRAIN, descendants of the particle [MeV]

   private:
    static crossing undefined_crossing() {
      const double nan = std::numeric_limits<double>::quiet_NaN();
      return {vec_4d(nan, nan, nan, nan), mom_3d(nan, nan, nan), false};
    }

    std::vector<grain_truth_index> m_grain_hits;
    std::vector<tracker_truth_index> m_tracker_hits;
    std::vector<ecal_truth_index> m_ecal_hits;
    std::vector<segment> m_segments;
    vec_4d m_begin;
    vec_4d m_end;
  };

} // namespace sand::mc

UFW_DECLARE_UNMANAGED_DATA(sand::mc::grain_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::mc::tracker_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::mc::ecal_truth_index)
UFW_DECLARE_UNMANAGED_DATA(sand::mc::true_track::segment)
SAND_DATA_COLLECTION(sand::mc, true_track, true_tracks)

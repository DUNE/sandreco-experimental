#include <edep_reader/edep_reader.hpp>
#include <geoinfo/drift_info.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/tracker_info.hpp>
#include <tracker/digi.h>

#include <ufw/process.hpp>

namespace sand::drift {

  class drift_fast_generic_digi : public ufw::process {
   public:
    drift_fast_generic_digi();
    void configure(const ufw::config& cfg) override;
    void run() override;

    // Public for the standalone tests (tests/standalone/drift): they need no geometry and no event, only wires built
    // by hand. Documented in drift_fast_generic_digi.cpp.

    std::map<const geoinfo::tracker_info::wire*, EDEPHit>
    split_hit(size_t, size_t, const geoinfo::tracker_info::wire_list&, const EDEPHit&);

    std::vector<tracker::digi> process_hits_for_wire(const std::vector<EDEPHit>&,
                                                     const sand::geoinfo::drift_info::wire&);

    std::pair<vec_4d, vec_4d> closest_points_hit_wire(const vec_4d& hit_start, const vec_4d& hit_stop, double v_drift,
                                                      const geoinfo::tracker_info::wire& w) const;

   private:
    /**
     * \brief Orders wires by DAQ channel.
     *
     * The hits are grouped per wire in a map whose iteration order sets the order of the random draws of the TDC
     * smearing and of the output digis. Ordered by channel (unique per wire), it is fixed by the geometry; ordered by
     * pointer, it would follow the memory addresses of the wires and change from run to run.
     */
    struct wire_by_channel {
      bool operator() (const geoinfo::tracker_info::wire* a, const geoinfo::tracker_info::wire* b) const {
        return a->daq_channel < b->daq_channel;
      }
    };

    /// The hits of the event grouped per wire, in DAQ channel order.
    using hits_by_wire_map = std::map<const geoinfo::tracker_info::wire*, std::vector<EDEPHit>, wire_by_channel>;

    hits_by_wire_map group_hits_by_wire();

    double calculate_wire_boundary_transverse(const geoinfo::tracker_info::wire*, const geoinfo::tracker_info::wire*,
                                              const xform_3d&, double transverse_start, double transverse_end,
                                              size_t wire_index) const;

    std::pair<pos_3d, pos_3d> interpolate_segment_endpoint(const pos_3d& start_local, double dx_local, double dy_local,
                                                           double dz_local, double segment_end_transverse,
                                                           const xform_3d& transform) const;

    EDEPHit create_segment_hit(const pos_3d& segment_start_global, const pos_3d& segment_end_global,
                               double segment_start_time, double time_direction, double total_time_span,
                               double segment_fraction, const EDEPHit& original_hit) const;

    void log_segment_debug(const pos_3d& segment_start_global, const pos_3d& segment_end_global,
                           const pos_3d& segment_end_local, double segment_length, double segment_fraction,
                           size_t wire_index) const;

    void digitize_hits_in_wires(const hits_by_wire_map&);

    double smear_time(double time);

    double get_min_time(const vec_4d& point, double v_signal_inwire, const geoinfo::tracker_info::wire& w) const;

   private:
    double m_drift_velocity;   //[mm/ns]
    double m_wire_velocity;    //[mm/ns]
    double m_sigma_tdc;        //[ns]
    double m_integration_time; //[ns]
    double m_dead_time;        //[ns]
    std::size_t m_nonfinite_arrivals  = 0; ///< Hits dropped in the current event: arrival time not finite
    std::size_t m_unknown_volume_hits = 0; ///< Hits skipped in the current event: an end not in a drift module
  };

} // namespace sand::drift

UFW_REGISTER_PROCESS(sand::drift::drift_fast_generic_digi)

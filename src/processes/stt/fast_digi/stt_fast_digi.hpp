#include <edep_reader/edep_reader.hpp>
#include <geoinfo/drift_info.hpp>
#include <geoinfo/geoinfo.hpp>
#include <geoinfo/stt_info.hpp>
#include <tracker/digi.h>

#include <ufw/process.hpp>

namespace sand::stt {

  class stt_fast_digi : public ufw::process {
   public:
    stt_fast_digi();
    void configure(const ufw::config& cfg) override;
    void run() override;

    // Public for the standalone tests (tests/standalone/stt): they need no geometry and no event, only wires built
    // by hand. Documented in stt_fast_digi.cpp.

    std::vector<tracker::digi> process_hits_for_wire(const std::vector<EDEPHit>& hits,
                                                                   const sand::geoinfo::stt_info::wire& wire);

    std::pair<vec_4d, vec_4d> closest_points_hit_wire(const vec_4d& hit_start, const vec_4d& hit_stop, double v_drift,
                                                      const geoinfo::tracker_info::wire& w) const;

   private:
    std::map<geo_id, std::vector<EDEPHit>> group_hits_by_tube();

    void digitize_hits_in_tubes(const std::map<geo_id, std::vector<EDEPHit>>& hits_by_tube);

    double smear_time(double time);

    double get_min_time(const vec_4d& point, double v_signal_inwire, const geoinfo::tracker_info::wire& w) const;

   private:
    double m_drift_velocity;   //[mm/ns]
    double m_wire_velocity;    //[mm/ns]
    double m_sigma_tdc;        //[ns]
    double m_integration_time; //[ns]
    double m_dead_time;        //[ns]
    std::size_t m_nonfinite_arrivals  = 0; ///< Hits dropped in the current event: arrival time not finite
    std::size_t m_unknown_volume_hits = 0; ///< Hits skipped in the current event: not inside a straw
  };

} // namespace sand::stt

UFW_REGISTER_PROCESS(sand::stt::stt_fast_digi)

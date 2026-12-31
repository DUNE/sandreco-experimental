#pragma once

#include <validation/association.hpp>
#include <validation/output_files.hpp>

#include <common/utils/settings_checks.h>
#include <tracker/digi.h>
#include <tracker/wire_hit.h>
#include <tracker/track.h>

#include <ufw/process.hpp>

#include <array>
#include <cstddef>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <vector>

class TFile;
class TTree;
class TH1D;
class TH2D;
class TEfficiency;

namespace sand::tracker {

  /// Validation of a collection of tracks against the Monte Carlo truth. See the .cpp.
  class track_validation : public ufw::process {
   public:
    /// Binning of a histogram axis: number of bins and range; the members start not set (s_unset_int, NaN)
    struct axis {
      int bins{sand::utils::s_unset_int}; ///< Number of bins, >= 1
      double min{validation::s_nan}; ///< Lower edge
      double max{validation::s_nan}; ///< Upper edge, > min
    };

    /// Kind of target of a vertex, from the name of its volume
    enum class target_material : int {
      none  = 0, ///< Not in a target
      c3h6  = 1, ///< A C3H6 (polypropylene) target
      c     = 2, ///< A graphite target
      other = 3, ///< A target of a generic station, of unknown material
    };

    /// Outcome of a fit in the ntuple
    enum class fit_status : int {
      succeeded = 1,
      failed    = 2,
    };

    /// One row of the ntuple of the tracks, and what the summary needs of a track
    struct track_row {
      long event{};                               ///< Context id
      int index{};                                ///< Position in the collection
      int status{};                               ///< fit_status of the validated fit
      std::string status_reason;                  ///< What failed in the validated fit; empty if it succeeded
      int fit_hypothesis{};                       ///< PDG code of the validated fit
      int direction{1};                           ///< Always 1: every fit goes against the motion
      int z_direction{};                          ///< Sign of p_z along the motion
      int sites{};                                ///< Planes with a hit of the track
      int hits{};                                 ///< Hits of the track
      int particle{};                             ///< Track id of the associated particle, -1 if none
      int owned{};                                ///< Hits owned by the particle
      double purity{validation::s_nan};           ///< owned / hits
      int track_class{};                          ///< validation::track_class: 0 matched, 1 clone, 2 fake
      int pdg{};                                  ///< PDG code of the particle; 0 if none or not in the truth
      double charge{validation::s_nan};           ///< Charge of the particle [e]
      bool primary{false};                        ///< The particle is a primary of edep-sim (no parent)
      bool reconstructable{false};                ///< The particle is reconstructable
      double p_start{validation::s_nan};          ///< True |p| at the start of the track [MeV]
      double theta_start{validation::s_nan};      ///< True polar angle at the start of the track, from +z [rad]
      double p_production{validation::s_nan};     ///< True |p| at production [MeV]
      double theta_production{validation::s_nan}; ///< True polar angle at production [rad]
      double chi2{validation::s_nan};             ///< chi2 of the fit
      double ndf{validation::s_nan};              ///< ndf of the fit
      double dp_over_p{validation::s_nan};        ///< (p_fit - p_true) / p_true at the start of the track
      std::array<double, state::s_dim> pulls{
          validation::s_nan, validation::s_nan, validation::s_nan,
          validation::s_nan, validation::s_nan, validation::s_nan}; ///< Pulls of x, y, tx, ty, q/p, t at the start
      /// Residuals (fit - true) of x, y [mm], tx, ty, q/p [1/MeV], t [ns] at the start
      std::array<double, state::s_dim> residuals{validation::s_nan, validation::s_nan, validation::s_nan,
                                                 validation::s_nan, validation::s_nan, validation::s_nan};
      double sides_correct{validation::s_nan};   ///< Fraction of the hits of the particle on the correct side
      int sides_checked{};                       ///< Hits of the particle whose side was checked
      double photon_fraction{validation::s_nan}; ///< Fraction of energy radiated in photons, first to last digit
      double loss_fraction{validation::s_nan};   ///< Fraction of energy lost, first to last digit
      std::vector<int> hyp_code;                 ///< Particle of each fit of the track
      std::vector<int> hyp_status;               ///< fit_status of each fit
      std::vector<double> hyp_chi2_ndf;          ///< chi2 / ndf of each fit
      std::vector<double> hyp_dp_over_p;         ///< dp/p at the start of the track of each fit
      std::vector<double> hyp_pull_qop;          ///< Pull of q/p at the start of the track of each fit
    };

    /// One row of the ntuple of the reconstructable particles
    struct particle_row {
      long event{};                           ///< Context id
      int track_id{};                         ///< Track id
      int pdg{};                              ///< PDG code
      double charge{};                        ///< Charge [e]
      bool primary{false};                    ///< A primary of edep-sim (no parent)
      int hits{};                             ///< Owned digits
      int n_stations_with_digits{};           ///< Stations with an owned digit
      double p_production{validation::s_nan}; ///< |p| at production [MeV]
      double theta_production{validation::s_nan}; ///< Polar angle at production [rad]
      double p_first{validation::s_nan};          ///< |p| at the first digit along the motion [MeV]
      bool found{false};                          ///< Has a primary match
      int track{-1};                              ///< Position of the primary match in the collection, -1 if none
      int clones{};                               ///< Number of clones
      double purity{validation::s_nan};           ///< Purity of the primary match
      bool stops{false}; ///< Stops in the tracker (mc_truth::particle_truth::stops_in_tracker())
      int end_volume{};  ///< mc_truth::end_volume of its last point
      double photon_fraction{validation::s_nan}; ///< Fraction of energy radiated in photons, first to last digit
      double loss_fraction{validation::s_nan};   ///< Fraction of energy lost, first to last digit
      double vertex_x{validation::s_nan};        ///< Vertex of its interaction [mm]
      double vertex_y{validation::s_nan};        ///< Vertex of its interaction [mm]
      double vertex_z{validation::s_nan};        ///< Vertex of its interaction [mm]
      int vertex_volume{};                       ///< mc_truth::end_volume of the vertex
      int vertex_target{};                       ///< target_material of the vertex
      int nucleus_pdg{};                         ///< PDG code of the target nucleus (GENIE); 0 without GENIE
    };

    track_validation();
    ~track_validation() override;
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// The histograms, efficiencies and trees of the output file, created in it at configure
    /// (track_validation_output.cpp)
    void book();
    /// Writes the JSON summary of the job; called by the destructor (track_validation_summary.cpp)
    void write_summary();

    // No defaults: the settings start not set (NaN, s_unset_count; m_genie and m_own_mass have no
    // initializer) and come from the keys
    double m_min_purity{validation::s_nan};       ///< Purity threshold of a matched track
    validation::reconstructable_cut m_cut;        ///< Cuts of a reconstructable particle
    double m_photon_threshold{validation::s_nan}; ///< Least photon energy of the radiated fraction [MeV]
    bool m_genie;                                 ///< Use sand::genie_reader for the vertex
    bool m_own_mass;            ///< Key fit: validate the fit with the mass of the true particle, not the one as a pion
    std::string m_label;        ///< Label of the sample in the summary
    std::string m_input;        ///< Public id of the tracks, for the summary
    std::string m_root_path;    ///< Path of the ROOT file
    std::string m_summary_path; ///< Path of the JSON summary
    std::map<std::string, axis> m_axes; ///< Binning of the histograms, by name
    validation::output_claims m_claims; ///< The output paths of this instance, held until the destructor

    std::unique_ptr<TFile> m_file;             ///< The ROOT file; owns the trees and histograms
    TTree* m_tracks_tree{nullptr};             ///< Ntuple of the tracks
    TTree* m_particles_tree{nullptr};          ///< Ntuple of the reconstructable particles
    std::map<std::string, TH1D*> m_h1;         ///< One-dimensional histograms, by name
    std::map<std::string, TH2D*> m_h2;         ///< Two-dimensional histograms, by name
    std::map<std::string, TEfficiency*> m_eff; ///< Efficiencies and rates, by name
    std::ofstream m_summary;                   ///< The JSON summary, opened at configure

    track_row m_track_row;                     ///< Row of the ntuple of the tracks
    particle_row m_particle_row;               ///< Row of the ntuple of the particles
    std::vector<track_row> m_track_rows;       ///< All the rows, for the summary
    std::vector<particle_row> m_particle_rows; ///< All the rows, for the summary
    std::map<int, std::string> m_names;        ///< Name of each PDG code seen
    long m_events{0};                          ///< Events processed
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::track_validation)

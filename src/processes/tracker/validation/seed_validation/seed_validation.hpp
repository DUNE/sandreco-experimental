#pragma once

#include <validation/association.hpp>
#include <validation/output_files.hpp>

#include <kalman_engine/kalman/session.hpp>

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
class TEfficiency;

namespace sand::tracker {

  /// Validation of the track seeds against the Monte Carlo truth. See the .cpp.
  class seed_validation : public ufw::process {
   public:
    /// One row of the ntuple of the seeds
    struct seed_row {
      long event{};                                  ///< Context id
      int index{};                                   ///< Position in the collection
      int window{};                                  ///< Index of its time window
      int hits{};                                    ///< Distinct digits
      int particle{};                                ///< Track id of the associated particle, -1 if none
      int owned{};                                   ///< Hits owned by the particle
      double purity{validation::s_nan};              ///< owned / hits
      int seed_class{};                              ///< validation::track_class: 0 primary match, 1 clone, 2 fake
      int pdg{};                                     ///< PDG code of the particle; 0 if none
      bool primary{false};                           ///< The particle is a primary of edep-sim
      bool reconstructable{false};                   ///< The particle is reconstructable
      int interaction{-1};                           ///< Interaction of the particle (of its top ancestor); -1 if none
      int views_min{};                               ///< Least number of views of the stations of its hits
      double z{validation::s_nan};                   ///< Seed plane [mm]
      std::array<double, track::state_size> state{}; ///< State of the seed
      std::array<double, track::state_size> sigma{}; ///< sqrt of the diagonal of its covariance
      std::array<double, track::state_size> truth{}; ///< True state on the seed plane; NaN if none
      std::array<double, track::state_size> residuals{}; ///< Seed minus truth
      std::array<double, track::state_size> pulls{};     ///< Residuals over sigma
      double p_true{validation::s_nan};                  ///< True |p| on the seed plane [MeV]
      double dp_over_p{validation::s_nan};               ///< (p_seed - p_true) / p_true
      bool charge_correct{false};                        ///< Sign of q/p correct
      double chi2{validation::s_nan};                    ///< chi2 of the seed (seeding::seed_quality())
      int ndf{};                                         ///< ndf of the seed (seeding::seed_quality())
    };

    /// One row of the ntuple of the reconstructable particles
    struct particle_row {
      long event{};                               ///< Context id
      int track_id{};                             ///< Track id
      int pdg{};                                  ///< PDG code
      bool primary{false};                        ///< A primary of edep-sim
      int interaction{-1};                        ///< Interaction (of the top ancestor)
      int hits{};                                 ///< Owned digits
      int n_stations_with_digits{};               ///< Stations with an owned digit
      double p_production{validation::s_nan};     ///< |p| at production [MeV]
      double theta_production{validation::s_nan}; ///< Polar angle at production [rad]
      bool found{false};                          ///< Has at least one matched seed
      int seeds{};                                ///< Number of matched seeds (primary match and clones)
    };

    /// One row of the ntuple of the pairs of matched seeds of one window
    struct pair_row {
      long event{};                      ///< Context id
      int window{};                      ///< Window
      int interaction_a{-1};             ///< Interaction of the particle of the first seed
      int interaction_b{-1};             ///< Interaction of the particle of the second seed
      bool same_interaction{false};      ///< The two interactions are the same
      double dt{validation::s_nan};      ///< Time of the first seed minus time of the second [ns]
      double sigma{validation::s_nan};   ///< sqrt of the sum of their time variances [ns]
      double dt_true{validation::s_nan}; ///< The same difference of the true times on their planes [ns]
    };

    seed_validation();
    ~seed_validation() override;
    void configure(const ufw::config& cfg) override;
    void run() override;

   private:
    /// The efficiencies and the trees of the output file, created in it at configure
    void book();
    /// Writes the JSON summary of the job; called by the destructor (seed_validation_summary.cpp)
    void write_summary();

    // No defaults: the settings start not set (NaN, s_unset_count) and come from the keys
    double m_min_purity{validation::s_nan};   ///< Purity threshold of a matched seed
    validation::reconstructable_cut m_cut;    ///< Cuts of a reconstructable particle
    std::string m_label;                      ///< Label of the sample in the summary
    std::string m_root_path;                  ///< Path of the ROOT file
    std::string m_summary_path;               ///< Path of the JSON summary
    validation::output_claims m_claims;       ///< The output paths of this instance, held until the destructor

    std::unique_ptr<TFile> m_file;            ///< The ROOT file; owns the trees and the efficiencies
    TTree* m_seeds_tree{nullptr};             ///< Ntuple of the seeds
    TTree* m_particles_tree{nullptr};         ///< Ntuple of the reconstructable particles
    TTree* m_pairs_tree{nullptr};             ///< Ntuple of the pairs of seeds of a window
    TEfficiency* m_efficiency_p{nullptr};     ///< Efficiency versus |p| at production
    TEfficiency* m_efficiency_theta{nullptr}; ///< Efficiency versus the polar angle at production
    std::ofstream m_summary;                  ///< The JSON summary, opened at configure

    seed_row m_seed_row;                       ///< Row of the ntuple of the seeds
    particle_row m_particle_row;               ///< Row of the ntuple of the particles
    pair_row m_pair_row;                       ///< Row of the ntuple of the pairs
    std::vector<seed_row> m_seed_rows;         ///< All the rows, for the summary
    std::vector<particle_row> m_particle_rows; ///< All the rows, for the summary
    std::vector<pair_row> m_pair_rows;         ///< All the rows, for the summary
    std::map<int, std::string> m_names;        ///< Name of each PDG code seen
    sand::tracker::kalman::session m_session;  ///< For seeding::seed_quality(), from the engine of the job
    bool m_session_ready{false};               ///< Whether m_session was made
    long m_quality_failures{0};                ///< Seeds whose seeding::seed_quality() is not ok
    long m_events{0};                          ///< Events processed
    long m_windows{0};                         ///< Windows processed
    long m_windows_two_interactions{0};        ///< Windows with matched seeds of at least two interactions
  };

} // namespace sand::tracker

UFW_REGISTER_PROCESS(sand::tracker::seed_validation)

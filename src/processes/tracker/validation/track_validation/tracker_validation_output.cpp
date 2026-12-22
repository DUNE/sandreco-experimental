#include <tracker_validation.hpp>
#include <tracker_validation_internal.hpp>

#include <TDirectory.h>
#include <TEfficiency.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTree.h>

#include <cstddef>
#include <string>

// The output file of sand::tracker::tracker_validation: its trees and histograms (the class is documented in
// tracker_validation.cpp)

namespace sand::tracker {

  namespace {

    namespace val = sand::tracker::validation;
    using tt      = sand::tracker::track;
    using sand::tracker::tracker_validation_internal::s_pull_names;

  } // namespace

  void tracker_validation::book() {
    TDirectory::TContext const in_file(m_file.get());
    auto const h1 = [this](const char* name, const char* title, const char* ax) {
      auto const& a = m_axes.at(ax);
      m_h1[name]    = new TH1D(name, title, a.bins, a.min, a.max);
    };
    auto const h2 = [this](const char* name, const char* title, const char* ax, const char* ay) {
      auto const& a = m_axes.at(ax);
      auto const& b = m_axes.at(ay);
      m_h2[name]    = new TH2D(name, title, a.bins, a.min, a.max, b.bins, b.min, b.max);
    };
    auto const eff = [this](const char* name, const char* title, const char* ax) {
      auto const& a = m_axes.at(ax);
      auto* e       = new TEfficiency(name, title, a.bins, a.min, a.max);
      e->SetDirectory(m_file.get());
      m_eff[name] = e;
    };
    eff("efficiency_p", "Efficiency;true |p| at production [MeV];efficiency", "momentum");
    eff("efficiency_theta", "Efficiency;true polar angle at production [rad];efficiency", "theta");
    eff("fake_rate_p", "Fake rate;true |p| at the start of the track [MeV];fake rate", "momentum");
    eff("clone_rate_p", "Clone rate;true |p| at the start of the track [MeV];clone rate", "momentum");
    h1("purity", "Hit purity of the tracks;purity;tracks", "purity");
    h1("dp_over_p", "Momentum at the start of the track;(p_{fit} - p_{true}) / p_{true};tracks", "dp_over_p");
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      std::string const name  = std::string("pull_") + s_pull_names[k];
      std::string const title = std::string("Pull of ") + s_pull_names[k] + " at the start of the track;pull;tracks";
      h1(name.c_str(), title.c_str(), "pull");
    }
    h1("chi2_ndf", "Fit quality;#chi^{2}/ndf;tracks", "chi2_ndf");
    h2("dp_over_p_vs_p", "Momentum at the start of the track;true |p| [MeV];(p_{fit} - p_{true}) / p_{true}",
       "momentum", "dp_over_p");
    h1("electron_photon_fraction", "e^{#pm}: energy radiated in photons;fraction;particles", "radiated_fraction");
    h1("electron_loss_fraction", "e^{#pm}: energy lost;fraction;particles", "radiated_fraction");
    h2("electron_dp_over_p_vs_photon_fraction", "e^{#pm};radiated fraction;(p_{fit} - p_{true}) / p_{true}",
       "radiated_fraction", "dp_over_p");
    h2("electron_dp_over_p_vs_loss_fraction", "e^{#pm};lost fraction;(p_{fit} - p_{true}) / p_{true}",
       "radiated_fraction", "dp_over_p");

    m_tracks_tree = new TTree("tracks", "Tracks against the truth, one row per track");
    auto& r       = m_track_row;
    m_tracks_tree->Branch("event", &r.event);
    m_tracks_tree->Branch("index", &r.index);
    m_tracks_tree->Branch("status", &r.status);
    m_tracks_tree->Branch("reason", &r.reason);
    m_tracks_tree->Branch("fit_hypothesis", &r.fit_hypothesis);
    m_tracks_tree->Branch("direction", &r.direction);
    m_tracks_tree->Branch("z_direction", &r.z_direction);
    m_tracks_tree->Branch("sites", &r.sites);
    m_tracks_tree->Branch("hits", &r.hits);
    m_tracks_tree->Branch("particle", &r.particle);
    m_tracks_tree->Branch("owned", &r.owned);
    m_tracks_tree->Branch("purity", &r.purity);
    m_tracks_tree->Branch("track_class", &r.track_class);
    m_tracks_tree->Branch("pdg", &r.pdg);
    m_tracks_tree->Branch("charge", &r.charge);
    m_tracks_tree->Branch("primary", &r.primary);
    m_tracks_tree->Branch("reconstructable", &r.reconstructable);
    m_tracks_tree->Branch("p_start", &r.p_start);
    m_tracks_tree->Branch("theta_start", &r.theta_start);
    m_tracks_tree->Branch("p_production", &r.p_production);
    m_tracks_tree->Branch("theta_production", &r.theta_production);
    m_tracks_tree->Branch("chi2", &r.chi2);
    m_tracks_tree->Branch("ndf", &r.ndf);
    m_tracks_tree->Branch("dp_over_p", &r.dp_over_p);
    for (std::size_t k = 0; k < tt::state_size; ++k) {
      m_tracks_tree->Branch((std::string("pull_") + s_pull_names[k]).c_str(), &r.pulls[k]);
      m_tracks_tree->Branch((std::string("residual_") + s_pull_names[k]).c_str(), &r.residuals[k]);
    }
    m_tracks_tree->Branch("sides_correct", &r.sides_correct);
    m_tracks_tree->Branch("sides_checked", &r.sides_checked);
    m_tracks_tree->Branch("photon_fraction", &r.photon_fraction);
    m_tracks_tree->Branch("loss_fraction", &r.loss_fraction);
    m_tracks_tree->Branch("hyp_code", &r.hyp_code);
    m_tracks_tree->Branch("hyp_status", &r.hyp_status);
    m_tracks_tree->Branch("hyp_chi2_ndf", &r.hyp_chi2_ndf);
    m_tracks_tree->Branch("hyp_dp_over_p", &r.hyp_dp_over_p);
    m_tracks_tree->Branch("hyp_pull_qop", &r.hyp_pull_qop);

    m_particles_tree = new TTree("particles", "Reconstructable true particles, one row per particle");
    auto& q          = m_particle_row;
    m_particles_tree->Branch("event", &q.event);
    m_particles_tree->Branch("track_id", &q.track_id);
    m_particles_tree->Branch("pdg", &q.pdg);
    m_particles_tree->Branch("charge", &q.charge);
    m_particles_tree->Branch("primary", &q.primary);
    m_particles_tree->Branch("hits", &q.hits);
    m_particles_tree->Branch("n_stations_with_digits", &q.n_stations_with_digits);
    m_particles_tree->Branch("stations_with_digits", &q.stations_with_digits);
    m_particles_tree->Branch("p_production", &q.p_production);
    m_particles_tree->Branch("theta_production", &q.theta_production);
    m_particles_tree->Branch("p_first", &q.p_first);
    m_particles_tree->Branch("found", &q.found);
    m_particles_tree->Branch("track", &q.track);
    m_particles_tree->Branch("clones", &q.clones);
    m_particles_tree->Branch("purity", &q.purity);
    m_particles_tree->Branch("stops", &q.stops);
    m_particles_tree->Branch("end_volume", &q.end_volume);
    m_particles_tree->Branch("photon_fraction", &q.photon_fraction);
    m_particles_tree->Branch("loss_fraction", &q.loss_fraction);
    m_particles_tree->Branch("vertex_x", &q.vertex_x);
    m_particles_tree->Branch("vertex_y", &q.vertex_y);
    m_particles_tree->Branch("vertex_z", &q.vertex_z);
    m_particles_tree->Branch("vertex_volume", &q.vertex_volume);
    m_particles_tree->Branch("vertex_target", &q.vertex_target);
    m_particles_tree->Branch("nucleus_pdg", &q.nucleus_pdg);
  }

} // namespace sand::tracker

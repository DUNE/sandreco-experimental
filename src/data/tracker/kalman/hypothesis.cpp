#include <kalman/hypothesis.hpp>

#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include <ufw/utils.hpp>

namespace sand::tracker::kalman {

  bool is_electron(int pdg) { return std::abs(pdg) == 11; }

  particle_hypothesis hypothesis_from_pdg(const sand::particle_table& table, int pdg) {
    // Before the table: the code is rejected whatever the table holds. Issue 174 removes this check.
    if (is_electron(pdg)) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::hypothesis_from_pdg: PDG code " + std::to_string(pdg)
                                            + " (electron or positron) is not supported: the electron energy-loss "
                                              "model is not implemented yet (issue 174)");
    }
    if (!table.contains(pdg)) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::hypothesis_from_pdg: PDG code " + std::to_string(pdg)
                                            + " is not in the particle table");
    }
    particle_hypothesis const h{table.mass(pdg), std::abs(table.charge(pdg))};
    // Written with ! so that NaN is rejected too
    if (!(h.abs_charge > 0.)) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::hypothesis_from_pdg: PDG code " + std::to_string(pdg)
                                            + " is a neutral particle");
    }
    if (!(h.mass >= 0.)) {
      UFW_EXCEPT(std::invalid_argument, "sand::tracker::kalman::hypothesis_from_pdg: PDG code " + std::to_string(pdg)
                                            + " has a negative mass in the particle table");
    }
    return h;
  }

} // namespace sand::tracker::kalman

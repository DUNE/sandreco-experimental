#include <validation/association.hpp>

#include <ufw/utils.hpp>

#include <algorithm>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace sand::tracker::validation {

  association associate(const std::vector<std::size_t>& digits,
                        const std::vector<sand::tracker::mc_truth::digit_truth>& truth, double min_purity) {
    association a;
    a.hits = digits.size();
    std::map<int, std::size_t> count; // ordered by track id: the lowest id wins a tie
    for (std::size_t i : digits) {
      if (i >= truth.size()) {
        UFW_EXCEPT(std::out_of_range,
                   fmt::format("sand::tracker::validation::associate: digit {} beyond the {} digits of the truth", i,
                               truth.size()));
      }
      int const owner = truth[i].owner;
      if (owner != mc_truth::no_particle) {
        ++count[owner];
      }
    }
    for (auto const& [id, n] : count) {
      if (n > a.owned) {
        a.particle = id;
        a.owned    = n;
      }
    }
    if (a.hits > 0) {
      a.purity = static_cast<double>(a.owned) / static_cast<double>(a.hits);
    }
    a.matched = a.particle != mc_truth::no_particle && a.purity >= min_purity;
    return a;
  }

  std::vector<std::size_t> distinct_hits(const sand::tracker::track& t) {
    std::vector<std::size_t> out;
    for (auto const& s : t.sites) {
      for (auto const& h : s.hits) {
        std::size_t const key = h.hit.get();
        if (std::find(out.begin(), out.end(), key) == out.end()) {
          out.push_back(key);
        }
      }
    }
    return out;
  }

  std::vector<track_class> classify(const std::vector<association>& assoc) {
    std::vector<track_class> out(assoc.size(), track_class::fake);
    std::map<int, std::size_t> best; // particle -> position of its primary match
    for (std::size_t i = 0; i < assoc.size(); ++i) {
      auto const& a = assoc[i];
      if (!a.matched) {
        continue;
      }
      auto const it = best.find(a.particle);
      if (it == best.end()) {
        best.emplace(a.particle, i);
        continue;
      }
      auto const& b = assoc[it->second];
      if (a.purity > b.purity || (a.purity == b.purity && a.owned > b.owned)) {
        it->second = i;
      }
    }
    for (std::size_t i = 0; i < assoc.size(); ++i) {
      if (assoc[i].matched) {
        out[i] = best.at(assoc[i].particle) == i ? track_class::matched : track_class::clone;
      }
    }
    return out;
  }

  std::optional<std::string> check(const reconstructable_cut& cut) {
    namespace su              = sand::utils;
    constexpr std::size_t top = std::numeric_limits<std::size_t>::max();
    return su::first(
        {su::integer("reconstructable.min_hits", cut.min_hits, std::size_t{1}, top),
         su::integer("reconstructable.min_stations_with_digits", cut.min_stations_with_digits, std::size_t{1}, top)});
  }

  std::optional<std::string> check_common_settings(double min_purity, const reconstructable_cut& cut,
                                                   const std::string& root_path, const std::string& summary_path) {
    namespace su = sand::utils;
    if (auto p = su::first({su::number("min_purity", min_purity, 0., false, 1.), check(cut)})) {
      return p;
    }
    for (auto const& [key, path] : {std::pair<const char*, const std::string&>{"output.root", root_path},
                                    std::pair<const char*, const std::string&>{"output.summary", summary_path}}) {
      if (path.empty()) {
        return std::string("'") + key + "' must be a nonempty path, got \"\".";
      }
    }
    return std::nullopt;
  }

  bool reconstructable(double charge, std::size_t hits, std::size_t stations_with_digits,
                       const reconstructable_cut& cut) {
    return charge != 0. && hits >= cut.min_hits && stations_with_digits >= cut.min_stations_with_digits;
  }

} // namespace sand::tracker::validation

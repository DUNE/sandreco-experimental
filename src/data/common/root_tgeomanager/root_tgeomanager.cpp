#include <root_tgeomanager.hpp>
#include <ufw/config.hpp>

#include <TGeoManager.h>
#include <TGeoMaterial.h>
#include <TList.h>

namespace sand {

  root_tgeomanager::root_tgeomanager(const ufw::config& cfg) {
    UFW_INFO("Constructing instance of root_tgeomanager at {}. Current gGeoManager = {}", fmt::ptr(this), fmt::ptr(gGeoManager));
    if (gGeoManager) {
      UFW_FATAL("Does not support multiple geomanagers. Existing instance at {}.", fmt::ptr(gGeoManager));
    }
    auto filepath = cfg.path_at("geometry");
    m_geomanager  = TGeoManager::Import(filepath.c_str());
    UFW_INFO("root_tgeomanager at {} now references m_geomenager {}. Current gGeoManager = {}", fmt::ptr(this), fmt::ptr(m_geomanager), fmt::ptr(gGeoManager));
    if (!m_geomanager) {
      UFW_ERROR("Cannot find valid TGeoManager in '{}'.", filepath.c_str());
    }
  }

  root_tgeomanager::~root_tgeomanager() {
    UFW_INFO("Destroying instance of root_tgeomanager at {}. Current gGeoManager = {}", fmt::ptr(this), fmt::ptr(gGeoManager));
    if (gGeoManager && (gGeoManager != m_geomanager)) {
      UFW_FATAL("Does not support multiple geomanagers. Existing instance at {}.", fmt::ptr(gGeoManager));
    }
  }

  root_tgeomanager::geonav_deleter::geonav_deleter(root_tgeomanager* p) : m_parent(p) {}

  void root_tgeomanager::geonav_deleter::operator() (tgeonav*) {}

  std::unique_ptr<root_tgeomanager::tgeonav, root_tgeomanager::geonav_deleter> root_tgeomanager::navigator() {
    auto nav = static_cast<tgeonav*>(m_geomanager->GetCurrentNavigator());
    return std::unique_ptr<root_tgeomanager::tgeonav, root_tgeomanager::geonav_deleter>(nav, this);
  }

  std::vector<const TGeoMaterial*> root_tgeomanager::materials() const {
    std::vector<const TGeoMaterial*> result;
    // Not expected with a loaded geometry, but a missing list must not be dereferenced
    TList const* list = m_geomanager ? m_geomanager->GetListOfMaterials() : nullptr;
    if (!list) {
      return result;
    }
    result.reserve(list->GetSize());
    for (TObject const* obj : *list) {
      // The list holds only TGeoMaterial objects (TGeoMixture derives from it): TGeoManager::AddMaterial takes a
      // TGeoMaterial, and TGeoManager itself casts the entries the same way (GetMaterial, FindDuplicateMaterial).
      // A dynamic_cast would only turn a broken ROOT invariant into a null pointer.
      result.push_back(static_cast<const TGeoMaterial*>(obj));
    }
    return result;
  }

} // namespace sand

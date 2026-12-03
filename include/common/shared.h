#pragma once

#include <common/data.h>
#include <common/version.h>

namespace sand {

  /**
   * \class sand::shared_object
   *
   * \brief Base class for objects that are shared between records within the same context.
   *
   * Shared objects (hits, vertices, etc. will derive from this in the future) are stored in a
   * per-context store and referenced from records through a typed index (key),
   * so that the same object can be referenced by any number of records without duplication.
   * The store and the records holding keys into it are streamed as branches of the same TTree
   * entry for the same context, so a key can never dangle on read-back.
   *
   * This class itself carries no data: it only exists to give the store a common element type
   * and a place for derived shared objects to hang their state.
   */
  class shared_object {
   public:
    shared_object() = default;

    virtual ~shared_object() = default;
  };

} // namespace sand

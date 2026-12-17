#define BOOST_TEST_MODULE keyed_store
#include <boost/test/included/unit_test.hpp>

#include <test_helpers.hpp>

#include <common/data.h>

#include <cstddef>
#include <stdexcept>

// A store of a test-only element type. The checks need no ufw context: neither the insertions nor key() resolve a key
// against the store of the current context.
namespace sand::test {
  struct element {
    int value{0};
  };
} // namespace sand::test

SAND_SHARED_COLLECTION(sand::test, element, test_elements)

using sand::test::test_elements;

BOOST_AUTO_TEST_CASE(key_of_existing_element_equals_minted_key) {
  test_elements store;
  std::vector<sand::test::test_elements_index> minted;
  for (int v = 0; v < 5; ++v) {
    minted.push_back(store.push_back({10 * v}));
  }
  for (std::size_t i = 0; i < store.size(); ++i) {
    auto const k = store.key(i);
    BOOST_TEST(k == minted[i]);
    BOOST_TEST(k.get() == i);
  }
}

BOOST_AUTO_TEST_CASE(key_out_of_range_throws) {
  test_elements store;
  BOOST_CHECK_THROW(store.key(0), std::out_of_range);
  store.push_back({1});
  BOOST_CHECK_NO_THROW(store.key(0));
  BOOST_CHECK_THROW(store.key(1), std::out_of_range);
}

FIX_TEST_EXIT

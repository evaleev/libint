/*
 *  Copyright (C) 2004-2026 Edward F. Valeev
 *
 *  This file is part of Libint library.
 *
 *  Libint library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Libint library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with Libint library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#ifndef _libint2_src_lib_libint_initialize_h_
#define _libint2_src_lib_libint_initialize_h_

#include <libint2/util/cxxstd.h>
#if LIBINT2_CPLUSPLUS_STD < 2011
#error "Libint2 C++ API requires C++11 support"
#endif

#include <libint2.h>
#include <libint2/deriv_map.h>
#include <libint2/shgshell_ordering.h>
#include <libint2/util/deprecated.h>
#include <libint2/util/singleton.h>

#include <atomic>
#include <cassert>
#include <iostream>
#include <stdexcept>

namespace libint2 {

namespace detail {
/// represents the initialized state of the library: created by
/// libint2::initialize() , destroyed by libint2::finalize() (or, if that is
/// not called, when the static objects are destroyed), and owns all data whose
/// lifetime is that of the initialized library
struct __initializer {
  __initializer() { LIBINT2_PREFIXED_NAME(libint2_static_init)(); }
  ~__initializer() { LIBINT2_PREFIXED_NAME(libint2_static_cleanup)(); }

  /// the derivative index permutation maps used by Engine
  const DerivIndexMapTable deriv_maps;
};

/// @param[in] deriv_order the order of differentiation
/// @param[in] braket the BraKet type
/// @return the derivative index permutation map of the initialized library for
/// the given order of differentiation and BraKet type; the reference is valid
/// until libint2::finalize() is called
/// @throw std::logic_error if the library is not initialized, or if maps are
/// not implemented for @p braket
/// @throw std::out_of_range if @p deriv_order is not in
/// [1, DerivMapGenerator::max_deriv_order()]
inline const Tensor<size_t>& deriv_index_map(std::size_t deriv_order,
                                             BraKet braket) {
  // N.B. must not create the instance
  const __initializer* initializer =
      managed_singleton<__initializer>::instance_if_exists();
  if (initializer == nullptr)
    throw std::logic_error(
        "libint2::detail::deriv_index_map(): Libint is not initialized, "
        "call libint2::initialize() first");
  return initializer->deriv_maps(deriv_order, braket);
}

inline std::atomic<bool>& verbose_accessor() {
  static std::atomic<bool> value{false};
  return value;
}
inline std::ostream*& verbose_stream_accessor() {
  static std::ostream* value = &std::clog;
  return value;
}
inline std::atomic<SHGShellOrdering>& solid_harmonics_ordering_accessor() {
  static std::atomic<SHGShellOrdering> value{
      libint2::SHGShellOrdering_Standard};
  return value;
}
}  // namespace detail

/// checks if the libint has been initialized.
/// @return true, if libint2::initialize() has been called since the last (if
/// any) call to libint2::finalize()
inline bool initialized() {
  using namespace detail;
  return managed_singleton<__initializer>::instance_exists();
}
/// initializes the libint library if not currently initialized, no-op otherwise
/// @note libint2::initialize() and libint2::finalize() are not synchronized:
///       they must not be called concurrently with each other, with
///       libint2::initialized() , or with the construction, use, or
///       destruction of any libint2::Engine . Typical use is to call
///       libint2::initialize() once, before any thread starts using Libint,
///       and libint2::finalize() once, after all Engine objects have been
///       destroyed.
/// @param[in] verbose boolean flag that controls the verbosity of messages
/// produced by libint in std::clog . If false, no messages
///            will be produced. The default is false.
inline void initialize(bool verbose = false) {
  if (!initialized()) {
    using namespace detail;
    LIBINT_MAYBE_UNUSED __initializer* x =
        managed_singleton<__initializer>::instance();
    assert(x != nullptr);
    verbose_accessor() = verbose;

    // initialize() functions that take `SHGShellOrdering sho` as an argument
    // aren't provided because
    // * (a) with casting, it's hard to disentangle from `bool verbose`
    // * (b) a separate setter is needed anyways for cases like the Python
    // module, where initialize(sho) lives in libint code
    // * code in initializer would go here as
    // `solid_harmonics_ordering_accessor() = sho;`
  }
}

/// initializes the libint library if not currently initialized, no-op otherwise
/// @param[in] os the output stream to which verbose diagnostics will be written
/// (if @c initialize(true) is used, will write to @c std::clog )
inline void initialize(std::ostream& os) {
  if (!initialized()) {
    initialize(true);
    using namespace detail;
    verbose_stream_accessor() = &os;
  }
}
/// finalizes the libint library if currently initialized, no-op otherwise;
/// releases the resources acquired by libint2::initialize() .
/// The library can be initialized again by calling libint2::initialize() .
/// @note see the notes for libint2::initialize(bool) for the synchronization
///       requirements
inline void finalize() {
  if (initialized()) {
    using namespace detail;
    managed_singleton<__initializer>::delete_instance();
    verbose_accessor() = true;
    verbose_stream_accessor() = &std::clog;
    solid_harmonics_ordering_accessor() = libint2::SHGShellOrdering_Standard;
  }
}
/// Setter for the SHGShellOrdering
/// @warning this must be called before the first Engine has been created,
///          thus best to call BEFORE libint2::initialize()
inline void set_solid_harmonics_ordering(SHGShellOrdering sho) {
  detail::solid_harmonics_ordering_accessor() = sho;
}
/// Accessor for the SHGShellOrdering
/// @return the val for Operator::nucleus
inline SHGShellOrdering solid_harmonics_ordering() {
  return detail::solid_harmonics_ordering_accessor();
}
/// Accessor for the disgnostics stream
/// @return the stream to which the diagnostics will be written if verbose()
/// returns true
inline std::ostream& verbose_stream() {
  return *detail::verbose_stream_accessor();
}
/// Accessor for the verbose flag
/// @return true if the library is permitted to generate diagnostic messages to
/// the stream returned by verbose_stream(); always returns false
///         if @c initialized()==false
inline bool verbose() {
  if (initialized()) {
    return detail::verbose_accessor();
  } else {
    return false;
  }
}
}  // namespace libint2

#endif /* _libint2_src_lib_libint_initialize_h_ */

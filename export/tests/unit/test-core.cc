/*
 *  Copyright (C) 2004-2024 Edward F. Valeev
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

#include <libint2/solidharmonics.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "catch.hpp"
#include "fixture.h"

TEST_CASE("SolidHarmonicsCoefficients ctor", "[shell]") {
  using libint2::solidharmonics::SolidHarmonicsCoefficients;
  REQUIRE_NOTHROW(SolidHarmonicsCoefficients<long double>::instance(10));
  auto sh12 = SolidHarmonicsCoefficients<long double>::instance(12);
  CHECK_NOTHROW(sh12.coeff(12, 0, 0, 0, 12));
  CHECK(sh12.coeff(12, 0, 0, 0, 12) == Approx(1));
  CHECK_NOTHROW(
      SolidHarmonicsCoefficients<long double>::make_instance(25).coeff(25, 0, 0,
                                                                       0, 25));
  CHECK(SolidHarmonicsCoefficients<long double>::make_instance(25).coeff(
            25, 0, 0, 0, 25) == Approx(1));
}

TEST_CASE("Shell ctor", "[shell]") {
  REQUIRE_NOTHROW(Shell{});
  auto s0 = Shell{};
  REQUIRE(s0.alpha.empty());
  REQUIRE(s0.contr.empty());
  REQUIRE(s0.max_ln_coeff.empty());

  REQUIRE_NOTHROW(Shell{{1}, {{2, false, {1}}}, {{0, 0, 0}}});
  auto s1 = Shell{{1}, {{2, false, {1}}}, {{0, 0, 0}}};
  REQUIRE(s1.alpha == libint2::svector<double>{1});
  REQUIRE(s1.contr.size() == 1);
  REQUIRE(s1.contr[0].l == 2);
  REQUIRE(!s1.contr[0].pure);
  REQUIRE(s1.contr[0].coeff.size() == 1);
  REQUIRE(s1.contr[0].coeff[0] ==
          Approx(1.64592278064949));  // (2./\[Pi])^(3/4) 2^l
                                      // \[Alpha]^((2l+3)/4) / Sqrt[(2l-1)!!]
  REQUIRE(s1.O == std::array<double, 3>{0, 0, 0});
}

TEST_CASE("Engine ctor", "[engine]") {
  REQUIRE_NOTHROW(Engine{});
  auto a = Engine{};
}

namespace libint2 {
namespace detail {
struct EngineLayoutInspector {
  /// @return the offset of the first byte of @p member within @p engine
  template <typename T>
  static std::ptrdiff_t begin(const Engine& engine, const T& member) {
    return reinterpret_cast<const char*>(&member) -
           reinterpret_cast<const char*>(&engine);
  }
  /// @return the offset of the byte past @p member within @p engine
  template <typename T>
  static std::ptrdiff_t end(const Engine& engine, const T& member) {
    return begin(engine, member) + static_cast<std::ptrdiff_t>(sizeof(T));
  }

  // the state of the Engine, in particular spbra_ and spket_ that compute()
  // writes, must keep a distance of at least false_sharing_guard_size bytes
  // from either end of the object, see
  // https://github.com/evaleev/libint/issues/478
  static void check(const Engine& e) {
    constexpr std::ptrdiff_t guard = Engine::false_sharing_guard_size;
    constexpr std::ptrdiff_t size = sizeof(Engine);
    // the guards are the first and the last data members, hence any member
    // added later is between them; N.B. guard_back_ can be followed by tail
    // padding, which is smaller than the alignment of Engine
    CHECK(begin(e, e.guard_front_) == 0);
    CHECK(size - end(e, e.guard_back_) <
          static_cast<std::ptrdiff_t>(alignof(Engine)));
    CHECK(begin(e, e.oper_) >= guard);
    CHECK(begin(e, e.spbra_) >= guard);
    CHECK(end(e, e.spket_) <= size - guard);
    CHECK(end(e, e.buildfnptrs_) <= size - guard);
  }
};
}  // namespace detail
}  // namespace libint2

TEST_CASE("Engine keeps its state away from its neighbors", "[engine]") {
  libint2::detail::EngineLayoutInspector::check(Engine{});
}

TEST_CASE("Engine::set", "[engine]") {
  REQUIRE_THROWS_AS(Engine{}.set(Operator::overlap),
                    Engine::using_default_initialized);
  REQUIRE_THROWS_AS(Engine{}.set(BraKet::x_x),
                    Engine::using_default_initialized);
  REQUIRE_NOTHROW(Engine{}.set(CartesianShellNormalization::uniform));
  REQUIRE_NOTHROW(Engine{}.prescale_by(1.5));
  REQUIRE_NOTHROW(Engine(Operator::overlap, 1, 0)
                      .set(CartesianShellNormalization::uniform)
                      .set_precision(1e-20)
                      .set(Operator::overlap)
                      .prescale_by(1.3)
                      .set(BraKet::x_x));
}

namespace {

// the task name of each Operator, in the order of Operator; an independent copy
// of LIBINT2_PP_NBODY_OPERATOR_LIST in engine.impl.h, from which the dispatch
// tables of Engine are generated
constexpr const char* task_names[] = {
    "overlap",       "kinetic",       "elecpot",
    "elecpot",       "elecpot",       "elecpot",
    "elecpot",       "1emultipole",   "2emultipole",
    "3emultipole",   "sphemultipole", "opVop",
    "opVop",         "opemuop",       "giao_overlap",
    "giao_kinetic",  "giao_elecpot",  "angmom",
    "eri",           "eri",           "eri",
    "eri",           "eri",           "eri",
    "eri",           "eri",           "eri",
    "eri",           "eri",           "eri",
    "coulomb_opop",  "coulomb_op",    "opop_coulomb_opop",
    "op_coulomb_op", "eri",           "giao_eri",
    "breit_gauge_op"};
static_assert(sizeof(task_names) / sizeof(task_names[0]) ==
                  static_cast<std::size_t>(Operator::last_oper) + 1,
              "add the task name of the new Operator to task_names");

/// @return the name of the task that computes the integrals of operator @p o
/// over braket @p bk with derivative order @p d, as reported by Engine (the
/// number of centers is omitted if it is the default for the rank of @p o)
std::string task_name(Operator o, BraKet bk, int d) {
  const auto default_ncenter = libint2::rank(o) == 1 ? 2 : 4;
  const auto ncenter = libint2::rank(bk);
  return (ncenter != default_ncenter ? std::to_string(ncenter)
                                     : std::string{}) +
         task_names[static_cast<int>(o)] +
         (d > 0 ? std::to_string(d) : std::string{});
}

// whether Engine::compute2_ptrs()[I] is Engine::compute2<o,bk,d> of the
// (o,bk,d) that I encodes, for each I
template <std::size_t... I>
std::array<bool, sizeof...(I)> compute2_ptrs_match(
    const std::vector<Engine::compute2_ptr_type>& ptrs,
    std::index_sequence<I...>) {
  constexpr auto o0 = static_cast<std::size_t>(Operator::first_2body_oper);
  constexpr auto bk0 = static_cast<std::size_t>(BraKet::first_2body_braket);
  constexpr auto nbk = libint2::nbrakets_2body;
  constexpr auto nd = libint2::nderivorders_2body;
  return {{(ptrs.at(I) ==
            static_cast<Engine::compute2_ptr_type>(
                &Engine::compute2<static_cast<Operator>(o0 + I / (nbk * nd)),
                                  static_cast<BraKet>(bk0 + (I / nd) % nbk),
                                  I % nd>))...}};
}

}  // namespace

TEST_CASE("Engine::compute2_ptrs", "[engine]") {
  constexpr auto n = libint2::nopers_2body * libint2::nbrakets_2body *
                     libint2::nderivorders_2body;
  const auto& ptrs = Engine{}.compute2_ptrs();
  REQUIRE(ptrs.size() == n);
  const auto match = compute2_ptrs_match(ptrs, std::make_index_sequence<n>{});
  for (std::size_t i = 0; i != n; ++i) {
    INFO("compute2_ptrs()[" << i << "]");
    CHECK(match[i]);
  }
}

// _initialize() selects the kernels for (Operator, rank of BraKet, derivative
// order). With max_l beyond the kernels it throws lmax_exceeded, which names
// the selected task. If the library has no kernels for the combination it
// throws nothing, or Engine rejects the combination (std::invalid_argument).
TEST_CASE("Engine selects the kernels of each operator", "[engine]") {
  // beyond the kernels of any task: LIBINT2_MAX_AM is not, e.g. the 3-center
  // ERIs can have higher angular momenta (LIBINT2_ERI3_MAX_AM); without kernels
  // Engine builds the core evaluators for max_l, and those with tables throw
  // std::invalid_argument
  const auto max_l = 64;
  std::set<std::string> tasks_found;
  for (int oi = static_cast<int>(Operator::first_oper);
       oi <= static_cast<int>(Operator::last_oper); ++oi) {
    const auto o = static_cast<Operator>(oi);
    const auto brakets =
        libint2::rank(o) == 1
            ? std::vector<BraKet>{BraKet::x_x}
            : std::vector<BraKet>{BraKet::xx_xx, BraKet::xs_xx, BraKet::xx_xs,
                                  BraKet::xs_xs};
    for (auto bk : brakets) {
      for (int d = 0; d <= LIBINT2_MAX_DERIV_ORDER; ++d) {
        const auto expected = task_name(o, bk, d);
        INFO("Operator #" << oi << " BraKet #" << static_cast<int>(bk)
                          << " deriv_order=" << d << ": expected task "
                          << expected);
        try {
          Engine(o, 1, max_l, d, std::numeric_limits<double>::epsilon(),
                 libint2::default_params(o), bk);
        } catch (const Engine::lmax_exceeded& e) {
          CHECK(std::string(e.task_name()) == expected);
          tasks_found.insert(e.task_name());
        } catch (const std::exception&) {
          // the combination is rejected, or there are no kernels for it
        }
      }
    }
  }
  // the kernels of these tasks, if the library has them, must be found
  // (LIBINT2_TASK_EXISTS_* always include the number of centers)
  const auto check_found = [&](const char* task) {
    INFO("task " << task);
    CHECK(tasks_found.count(task) == 1);
  };
#if LIBINT2_TASK_EXISTS_2overlap
  check_found("overlap");
#endif
#if LIBINT2_TASK_EXISTS_2elecpot1
  check_found("elecpot1");
#endif
#if LIBINT2_TASK_EXISTS_4eri
  check_found("eri");
#endif
#if LIBINT2_TASK_EXISTS_4eri1
  check_found("eri1");
#endif
#if LIBINT2_TASK_EXISTS_3eri
  check_found("3eri");
#endif
#if LIBINT2_TASK_EXISTS_2eri
  check_found("2eri");
#endif
}

template <typename RealBuf>
void check_uniform(int l, RealBuf&& S) {
  const auto n = (l + 1) * (l + 2) / 2;
  for (int i = 0; i != n; ++i) {
    REQUIRE(S[i * n + i] == Approx(1.));
  }
};

template <typename RealBuf>
void check_std_2(RealBuf&& S) {
  REQUIRE(S[0] == Approx(1.));
  REQUIRE(S[7] == Approx(1. / 3));
  REQUIRE(S[14] == Approx(1. / 3));
  REQUIRE(S[21] == Approx(1.));
  REQUIRE(S[28] == Approx(1. / 3));
  REQUIRE(S[35] == Approx(1.));
};

template <typename RealBuf>
void check_std_3(RealBuf&& S) {
  REQUIRE(S[0] == Approx(1.));
  REQUIRE(S[11] == Approx(1. / 5));
  REQUIRE(S[22] == Approx(1. / 5));
  REQUIRE(S[33] == Approx(1. / 5));
  REQUIRE(S[44] == Approx(1. / 15));
  REQUIRE(S[55] == Approx(1. / 5));
  REQUIRE(S[66] == Approx(1.));
  REQUIRE(S[77] == Approx(1. / 5));
  REQUIRE(S[88] == Approx(1. / 5));
  REQUIRE(S[99] == Approx(1.));
};

// The classes that borrow the angular momentum limits of another class (the
// GIAO ERIs, the Breit gauge integrals) have configuration components of their
// own, so that their presence can be required by find_package(Libint2
// COMPONENTS ...) and queried by libint2::supports(). The components reported
// by the library must be exactly those of the kernels that it contains, as
// described by the LIBINT2_TASK_EXISTS_*, LIBINT2_DERIV_*_ORDER, and
// LIBINT2_MAX_AM_* macros
TEST_CASE("configuration components of GIAO and Breit gauge integrals",
          "[configuration]") {
  const std::string configuration = libint2::configuration_accessor();
  // a library that does not report its configuration has nothing to check
  if (configuration.find("_d0") == std::string::npos) return;

  const std::string am_lower = "spdfghiklmnoq";
  const std::string am_upper = "SPDFGHIKLMNOQ";
  const int am_end = static_cast<int>(am_lower.size());

  // angular momentum limits for each derivative order; the macros of the
  // derivative orders above 2 cannot be enumerated, hence such orders are not
  // checked
  // 4-center GIAO ERIs
  std::vector<int> giao4_lmax;
#if LIBINT2_TASK_EXISTS_4giao_eri
  giao4_lmax.push_back(LIBINT2_MAX_AM_giao_eri);
#if LIBINT2_DERIV_GIAO_ERI_ORDER > 0
  giao4_lmax.push_back(LIBINT2_MAX_AM_giao_eri1);
#endif
#if LIBINT2_DERIV_GIAO_ERI_ORDER > 1
  giao4_lmax.push_back(LIBINT2_MAX_AM_giao_eri2);
#endif
#endif
  // 3-center classes: {fitting center, paired centers}
  std::vector<std::pair<int, int>> giao3_lmax, breit3_lmax;
#if LIBINT2_TASK_EXISTS_3giao_eri
  giao3_lmax.emplace_back(LIBINT2_MAX_AM_3giao_eri, LIBINT2_MAX_AM_default);
#if LIBINT2_DERIV_GIAO_ERI3_ORDER > 0
  giao3_lmax.emplace_back(LIBINT2_MAX_AM_3giao_eri1, LIBINT2_MAX_AM_default1);
#endif
#if LIBINT2_DERIV_GIAO_ERI3_ORDER > 1
  giao3_lmax.emplace_back(LIBINT2_MAX_AM_3giao_eri2, LIBINT2_MAX_AM_default2);
#endif
#endif
#if LIBINT2_TASK_EXISTS_3breit_gauge_op
  breit3_lmax.emplace_back(LIBINT2_MAX_AM_3breit_gauge_op,
                           LIBINT2_MAX_AM_default);
#endif
  const int max_deriv_order_checked = 2;

  // the components that the library must report
  std::set<std::string> expected;
  bool am_has_code = true;  // false if an angular momentum has no letter
  auto suffix = [](std::size_t d) { return "_d" + std::to_string(d); };
  for (std::size_t d = 0; d != giao4_lmax.size(); ++d) {
    for (int l = 0; l <= giao4_lmax[d]; ++l) {
      if (l >= am_end) {
        am_has_code = false;
        break;
      }
      expected.insert("giaoeri_" + std::string(4, am_lower[l]) + suffix(d));
    }
  }
  // the fitting function is reported both ways: the 3-center kernels of
  // these classes never assume a solid harmonics fitting shell; only the
  // codes whose fitting function has at least the angular momentum of the
  // paired functions are enumerated
  auto expect3 = [&](const std::string& cls,
                     const std::vector<std::pair<int, int>>& lmax) {
    for (std::size_t d = 0; d != lmax.size(); ++d) {
      for (int lfit = 0; lfit <= lmax[d].first; ++lfit) {
        if (lfit >= am_end) {
          am_has_code = false;
          break;
        }
        for (int lpr = 0; lpr <= std::min(lfit, lmax[d].second); ++lpr) {
          const std::string paired(2, am_lower[lpr]);
          expected.insert(cls + "_" + paired + am_upper[lfit] + suffix(d));
          expected.insert(cls + "_" + paired + am_lower[lfit] + suffix(d));
        }
      }
    }
  };
  expect3("giaoeri", giao3_lmax);
  expect3("breitgauge", breit3_lmax);
  // the codes of angular momenta without a letter are not well-formed
  if (!am_has_code) return;

  // the components that the library reports for these classes
  std::set<std::string> reported;
  {
    std::stringstream ss(configuration);
    std::string code;
    while (std::getline(ss, code, ';')) {
      if (code.rfind("giaoeri_", 0) != 0 && code.rfind("breitgauge_", 0) != 0)
        continue;
      const auto d = std::stoi(code.substr(code.rfind("_d") + 2));
      if (d <= max_deriv_order_checked) reported.insert(code);
    }
  }

  for (const auto& code : expected) {
    INFO("kernels exist, but the library does not report " << code);
    CHECK(reported.count(code) == 1);
    CHECK(libint2::supports(code));
  }
  for (const auto& code : reported) {
    INFO("the library reports " << code << ", but has no such kernels");
    CHECK(expected.count(code) == 1);
  }
}

TEST_CASE("cartesian uniform normalization", "[engine][conventions]") {
#if defined(LIBINT2_SUPPORT_ONEBODY) && defined(LIBINT2_SUPPORT_ERI)
  if (LIBINT_CGSHELL_ORDERING != LIBINT_CGSHELL_ORDERING_STANDARD) return;

  std::vector<Shell> obs{Shell{{1.0}, {{2, false, {1.0}}}, {{0.0, 0.0, 0.0}}},
                         Shell{{1.0}, {{3, false, {1.0}}}, {{0.0, 0.0, 0.0}}}};
  {
    const auto lmax = std::min(3, LIBINT2_MAX_AM_overlap);
    if (lmax >= 2) {
      auto engine = Engine(Operator::overlap, 1, lmax);
      engine.compute(obs[0], obs[0]);
      check_std_2(engine.results()[0]);
      engine.set(CartesianShellNormalization::uniform).compute(obs[0], obs[0]);
      check_uniform(2, engine.results()[0]);

      if (lmax >= 3) {
        engine.set(CartesianShellNormalization::standard)
            .compute(obs[1], obs[1]);
        check_std_3(engine.results()[0]);
        engine.set(CartesianShellNormalization::uniform)
            .compute(obs[1], obs[1]);
        check_uniform(3, engine.results()[0]);
      }
    }
  }
  {
    const auto lmax = std::min(3, LIBINT2_MAX_AM_eri);
    if (lmax >= 2) {
      auto engine = Engine(Operator::delta, 1, lmax);
      engine.compute(Shell::unit(), obs[0], obs[0], Shell::unit());
      check_std_2(engine.results()[0]);
      engine.set(CartesianShellNormalization::uniform)
          .compute(obs[0], Shell::unit(), Shell::unit(), obs[0]);
      check_uniform(2, engine.results()[0]);

      if (lmax >= 3) {
        engine.set(CartesianShellNormalization::standard)
            .compute(Shell::unit(), obs[1], Shell::unit(), obs[1]);
        check_std_3(engine.results()[0]);
        engine.set(CartesianShellNormalization::uniform)
            .compute(obs[1], Shell::unit(), obs[1], Shell::unit());
        check_uniform(3, engine.results()[0]);
      }
    }
  }

#endif  // LIBINT2_SUPPORT_ONEBODY
}

// the derivative index permutation maps are owned by the initialized library:
// libint2::finalize() releases them, libint2::initialize() generates them
// (#482)
TEST_CASE("derivative index maps", "[initialize]") {
  using libint2::BraKet;
  using libint2::detail::deriv_index_map;
  REQUIRE(libint2::initialized());

  // finalize() resets the solid harmonics ordering
  const auto sho = libint2::solid_harmonics_ordering();
  // if an assertion fails between finalize() and initialize() the tests that
  // follow must still find the library initialized, with the same ordering
  struct Restore {
    libint2::SHGShellOrdering sho;
    ~Restore() {
      if (!libint2::initialized()) {
        libint2::set_solid_harmonics_ordering(sho);
        libint2::initialize();
      }
    }
  } restore{sho};

  const std::size_t dmax = libint2::DerivMapGenerator::max_deriv_order();
  REQUIRE(dmax == static_cast<std::size_t>(LIBINT2_MAX_DERIV_ORDER));
  auto validate = [&]() {
    for (auto braket : {BraKet::xx_xx, BraKet::xs_xx}) {
      const std::size_t ncenters = braket == BraKet::xx_xx ? 4 : 3;
      // {swap_braket, swap_bra, swap_ket}; BraKet::xs_xx only has maps for
      // swap_ket
      const std::vector<std::array<std::size_t, 3>> swaps =
          braket == BraKet::xx_xx
              ? std::vector<std::array<std::size_t, 3>>{{0, 0, 0}, {0, 0, 1},
                                                        {0, 1, 0}, {0, 1, 1},
                                                        {1, 0, 0}, {1, 0, 1},
                                                        {1, 1, 0}, {1, 1, 1}}
              : std::vector<std::array<std::size_t, 3>>{{0, 0, 0}, {0, 0, 1}};
      for (std::size_t d = 1; d <= dmax; ++d) {
        REQUIRE_NOTHROW(deriv_index_map(d, braket));
        const auto& map = deriv_index_map(d, braket);
        // the maps are const, their data must be readable
        REQUIRE(map.data() == &map(size_t(0), size_t(0), size_t(0), size_t(0)));
        REQUIRE(map.data(size_t(0), size_t(0), size_t(1), size_t(0)) ==
                &map(size_t(0), size_t(0), size_t(1), size_t(0)));
        const std::size_t nderivs =
            libint2::num_geometrical_derivatives(ncenters, d);
        for (const auto& swap : swaps) {
          const bool no_swap = swap[0] + swap[1] + swap[2] == 0;
          const bool one_swap = swap[0] + swap[1] + swap[2] == 1;
          std::set<std::size_t> image;
          bool is_identity = true;
          bool is_involution = true;
          bool in_range = true;
          for (std::size_t i = 0; i != nderivs; ++i) {
            const std::size_t j = map(swap[0], swap[1], swap[2], i);
            if (j >= nderivs) {
              in_range = false;
              break;
            }
            image.insert(j);
            if (j != i) is_identity = false;
            if (map(swap[0], swap[1], swap[2], j) != i) is_involution = false;
          }
          CAPTURE(d, ncenters, swap);
          // each map is a permutation of the derivative indices ...
          REQUIRE(in_range);
          REQUIRE(image.size() == nderivs);
          // ... that is trivial only if nothing is swapped ...
          REQUIRE(is_identity == no_swap);
          // ... and swapping twice is a no-op
          if (one_swap) REQUIRE(is_involution);
        }
      }
      REQUIRE_THROWS_AS(deriv_index_map(0, braket), std::out_of_range);
      REQUIRE_THROWS_AS(deriv_index_map(dmax + 1, braket), std::out_of_range);
    }
    REQUIRE_THROWS_AS(deriv_index_map(1, BraKet::xx_xs), std::logic_error);
  };

  // Engine is the user of the maps: derivative integrals of every permutation
  // of a shell quartet (some of which Engine must permute, whatever the
  // canonical order of the library) must not be affected by
  // finalize()/initialize()
#if defined(LIBINT2_SUPPORT_ERI) && LIBINT_INCLUDE_ERI >= 1
#define LIBINT2_TEST_DERIV_INDEX_MAPS_WITH_ENGINE 1
  using libint2::Engine;
  using libint2::Operator;
  using libint2::Shell;
  const std::vector<Shell> shells{
      Shell{{1.0, 0.3}, {{0, false, {0.9, 0.3}}}, {{0.0, 0.0, 0.0}}},
      Shell{{2.0, 0.4}, {{1, false, {0.8, -0.2}}}, {{1.0, 1.0, 1.0}}},
      Shell{{1.5}, {{0, false, {1.0}}}, {{-1.0, 0.5, 0.0}}},
      Shell{{0.7}, {{1, false, {1.0}}}, {{0.0, -1.0, 2.0}}},
  };
  // all shell sets of all permutations of the quartet, concatenated
  auto compute_derivs = [&shells](Engine& engine) {
    std::vector<double> result;
    std::array<std::size_t, 4> p{0, 1, 2, 3};
    do {
      const auto& buf = engine.compute(shells[p[0]], shells[p[1]], shells[p[2]],
                                       shells[p[3]]);
      const std::size_t n = shells[0].size() * shells[1].size() *
                            shells[2].size() * shells[3].size();
      for (const auto* shellset : buf) {
        REQUIRE(shellset != nullptr);
        result.insert(result.end(), shellset, shellset + n);
      }
    } while (std::next_permutation(p.begin(), p.end()));
    return result;
  };
  Engine engine(Operator::coulomb, libint2::max_nprim(shells),
                libint2::max_l(shells), 1);
  const auto ref_derivs = compute_derivs(engine);
  REQUIRE(ref_derivs.size() ==
          24 * libint2::num_geometrical_derivatives(4, 1) * 9);
#endif

  validate();
  for (int cycle = 0; cycle != 3; ++cycle) {
    libint2::finalize();
    REQUIRE(!libint2::initialized());
    REQUIRE_THROWS_AS(deriv_index_map(1, BraKet::xx_xx), std::logic_error);
#ifdef LIBINT2_TEST_DERIV_INDEX_MAPS_WITH_ENGINE
    // Engines cannot be made, or compute integrals that need the maps, while
    // the library is not initialized
    REQUIRE_THROWS_AS(Engine(Operator::coulomb, libint2::max_nprim(shells),
                             libint2::max_l(shells), 1),
                      std::logic_error);
    REQUIRE_THROWS_AS(compute_derivs(engine), std::logic_error);
#endif

    libint2::set_solid_harmonics_ordering(sho);
    libint2::initialize();
    REQUIRE(libint2::initialized());
    validate();
#ifdef LIBINT2_TEST_DERIV_INDEX_MAPS_WITH_ENGINE
    // an Engine that was made before finalize() uses the maps of the
    // (re)initialized library, as does a new Engine
    REQUIRE(compute_derivs(engine) == ref_derivs);
    Engine new_engine(Operator::coulomb, libint2::max_nprim(shells),
                      libint2::max_l(shells), 1);
    REQUIRE(compute_derivs(new_engine) == ref_derivs);
#endif
  }
  REQUIRE(libint2::solid_harmonics_ordering() == sho);
}

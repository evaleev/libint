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

// Integrals of the gauge part of the Breit interaction,
//   g = -(1/2) (α₁·∇₁)(α₂·∇₂) r₁₂ = (1/2) [α₁·α₂/r₁₂ - (α₁·r₁₂)(α₂·r₁₂)/r₁₂³]
// (Breit minus Gaunt), for density fitting. They are geometric derivatives of
// integrals of the kernel r₁₂. The reference values used here are computed
// from the other form of the operator, with Coulomb integrals only: for a
// function X centered at A and any density f of electron 2,
//   ∂_{A,j} ∂_{A,i} (X | r₁₂ | f) = ( (∂_{A,i} X) (r₁ - r₂)_j | 1/r₁₂ | f ),
// where ∂_{A,i} is the derivative with respect to the center of X.

#include <libint2/deriv_iter.h>

#include <array>
#include <iostream>
#include <map>
#include <vector>

#include "catch.hpp"
#include "fixture.h"

#if defined(NO_LIBINT_COMPILER_CODE)
#include "../eri/eri.h"
#else
#include <test_eri/eri.h>
#endif

namespace {

typedef LIBINT2_REF_REALTYPE ref_real;

/// coef * prod_k (r - R)_k^q[k] * exp(-alpha |r - R|^2), with the exponent
/// and the center R kept by the user
struct prim_term {
  ref_real coef;
  std::array<int, 3> q;
};
typedef std::vector<prim_term> prim_expansion;

/// @return the derivative of @p f with respect to its center, direction @p k
prim_expansion dcenter(const prim_expansion &f, int k, ref_real alpha) {
  prim_expansion result;
  for (const auto &t : f) {
    auto up = t;
    up.coef *= 2 * alpha;
    ++up.q[k];
    result.push_back(up);
    if (t.q[k] > 0) {
      auto down = t;
      down.coef *= -t.q[k];
      --down.q[k];
      result.push_back(down);
    }
  }
  return result;
}

/// @return @p f multiplied by (r - R)_k
prim_expansion raise(const prim_expansion &f, int k) {
  auto result = f;
  for (auto &t : result) ++t.q[k];
  return result;
}

/// @return the Coulomb integral (a b | c d)
ref_real coulomb(const prim_expansion &a, ref_real alphaa, const ref_real *A,
                 const prim_expansion &b, ref_real alphab, const ref_real *B,
                 const prim_expansion &c, ref_real alphac, const ref_real *C,
                 const prim_expansion &d, ref_real alphad, const ref_real *D) {
  ref_real result = 0;
  for (const auto &ta : a)
    for (const auto &tb : b)
      for (const auto &tc : c)
        for (const auto &td : d)
          result += ta.coef * tb.coef * tc.coef * td.coef *
                    eri(ta.q[0], ta.q[1], ta.q[2], alphaa, A, tb.q[0], tb.q[1],
                        tb.q[2], alphab, B, tc.q[0], tc.q[1], tc.q[2], alphac,
                        C, td.q[0], td.q[1], td.q[2], alphad, D, 0);
  return result;
}

/// the unit function: an s Gaussian with zero exponent
const prim_expansion unit_function{{1, {{0, 0, 0}}}};

/// @return true, and prints the values, if @p value deviates from @p ref
bool deviates(ref_real ref, double value, const char *what, int i0, int i1,
              int elem) {
  const double ABSOLUTE_DEVIATION_THRESHOLD = 1.0E-12;
  const double RELATIVE_DEVIATION_THRESHOLD = 1.0E-9;
  const ref_real abs_error = abs(ref - ref_real(value));
  const ref_real relabs_error = abs(abs_error / ref);
  const bool not_ok = relabs_error > RELATIVE_DEVIATION_THRESHOLD &&
                      abs_error > ABSOLUTE_DEVIATION_THRESHOLD;
  if (not_ok)
    std::cout << what << " " << i0 << " " << i1 << " elem " << elem
              << " : ref = " << ref << " libint = " << value
              << " relabs_error = " << relabs_error
              << " abs_error = " << abs_error << std::endl;
  return not_ok;
}

}  // namespace

// The 2-center matrix of the gauge operator between fitting functions that
// carry Cartesian components j and i of a current,
//   (X e_j | g | Y e_i) = (1/2) ∂_{A,j} ∂_{A,i} (X | r₁₂ | Y),
// needs no kernel of its own: these are 2nd geometric derivatives of the
// 2-center integrals of Operator::r12. Since ∇² r = 2/r, its trace is the
// Coulomb integral.
#if defined(LIBINT2_SUPPORT_ERI2) && LIBINT2_DERIV_ERI2_ORDER >= 2
TEST_CASE("2-center gauge matrix from r12 second derivatives",
          "[engine][2-body]") {
  // s, p and d shells, contracted and uncontracted, on 3 centers
  std::vector<Shell> shells{
      Shell{{2.1, 0.6}, {{0, false, {0.4, 0.7}}}, {{0.0, 0.0, 0.0}}},
      Shell{{1.3}, {{1, false, {1.0}}}, {{0.4, -0.3, 0.6}}},
      Shell{{1.7, 0.5}, {{2, false, {0.6, 0.5}}}, {{-0.5, 0.8, 0.2}}},
  };
  const auto max_nprim = libint2::max_nprim(shells);
  const auto max_l = libint2::max_l(shells);

  Engine engine;
  try {
    engine = Engine(Operator::r12, max_nprim, max_l, 2);
    engine.set(BraKet::xs_xs);
  } catch (Engine::lmax_exceeded &) {  // skip the test if lmax exceeded
    return;
  }
  const auto &buf = engine.results();

  // position of each 2nd derivative among the shell sets
  std::map<std::array<unsigned int, 6>, int> set_index;
  {
    libint2::CartesianDerivIterator<2> diter(2);
    bool last = false;
    int n = 0;
    do {
      std::array<unsigned int, 6> key;
      for (int c = 0; c != 6; ++c) key[c] = (*diter)[c];
      set_index[key] = n++;
      last = diter.last();
      if (!last) diter.next();
    } while (!last);
  }

  const int nshell = shells.size();
  for (int s0 = 0; s0 != nshell; ++s0) {
    for (int s1 = 0; s1 != nshell; ++s1) {
      const auto &X = shells[s0];
      const auto &Y = shells[s1];
      engine.compute(X, Y);

      ref_real Aref[3], Bref[3];
      for (int k = 0; k < 3; ++k) {
        Aref[k] = X.O[k];
        Bref[k] = Y.O[k];
      }

      int ij = 0;

      int l0, m0, n0;
      LIBINT2_FOR_CART(l0, m0, n0, X.contr[0].l)

      int l1, m1, n1;
      LIBINT2_FOR_CART(l1, m1, n1, Y.contr[0].l)

      {
        const prim_expansion x{{1, {{l0, m0, n0}}}};
        const prim_expansion y{{1, {{l1, m1, n1}}}};
        // ref[j][i] = ∂_{A,j} ∂_{A,i} (X | r12 | Y)
        ref_real ref[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}};
        ref_real ref_coulomb = 0;
        for (uint p0 = 0; p0 < X.nprim(); p0++) {
          for (uint p1 = 0; p1 < Y.nprim(); p1++) {
            const ref_real alpha0 = X.alpha[p0];
            const ref_real alpha1 = Y.alpha[p1];
            const ref_real c01 =
                ref_real(X.contr[0].coeff[p0]) * Y.contr[0].coeff[p1];
            ref_coulomb +=
                c01 * coulomb(x, alpha0, Aref, unit_function, 0, Aref, y,
                              alpha1, Bref, unit_function, 0, Bref);
            for (int i = 0; i != 3; ++i) {
              const auto dx = dcenter(x, i, alpha0);
              for (int j = 0; j != 3; ++j) {
                ref[j][i] +=
                    c01 *
                    (coulomb(raise(dx, j), alpha0, Aref, unit_function, 0, Aref,
                             y, alpha1, Bref, unit_function, 0, Bref) -
                     coulomb(dx, alpha0, Aref, unit_function, 0, Aref,
                             raise(y, j), alpha1, Bref, unit_function, 0,
                             Bref) +
                     (Aref[j] - Bref[j]) *
                         coulomb(dx, alpha0, Aref, unit_function, 0, Aref, y,
                                 alpha1, Bref, unit_function, 0, Bref));
              }
            }
          }
        }

        double trace = 0;
        for (int j = 0; j != 3; ++j) {
          for (int i = j; i != 3; ++i) {
            std::array<unsigned int, 6> key{{0, 0, 0, 0, 0, 0}};
            ++key[j];
            ++key[i];
            const auto *set = buf[set_index.at(key)];
            REQUIRE(set != nullptr);
            REQUIRE(!deviates(ref[j][i], set[ij], "2-center", s0, s1, ij));
            // the reference must be symmetric, too
            REQUIRE(!deviates(ref[i][j], set[ij], "2-center (ji)", s0, s1, ij));
            if (i == j) trace += set[ij];
          }
        }
        REQUIRE(
            !deviates(2 * ref_coulomb, trace, "2-center trace", s0, s1, ij));
      }
      ++ij;
      LIBINT2_END_FOR_CART
      LIBINT2_END_FOR_CART
    }
  }
}
#endif  // LIBINT2_SUPPORT_ERI2 && LIBINT2_DERIV_ERI2_ORDER >= 2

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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

#include "breit_gauge_op_ref.h"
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
TEST_CASE("2-center Breit gauge matrix from r12 second derivatives",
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
    // N.B. give the braket here: the default one is BraKet::xx_xx, whose
    // 2nd-derivative kernels may have a lower angular momentum limit
    engine = Engine(Operator::r12, max_nprim, max_l, 2,
                    std::numeric_limits<double>::epsilon(),
                    libint2::default_params(Operator::r12), BraKet::xs_xs);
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

// The 3-center integrals of the gauge operator between a fitting function X
// (center A) that carries Cartesian component j of a current and the pair
// μ σ (σ·p ν) (centers C and D) are (i/2) (V_j + i Σ_m σ_m W_jm), with
//   V_j  = ∂_{A,j} (∇_A·∇_D) (X | r₁₂ | μ ν),
//   W_jm = ∂_{A,j} (∇_A × ∇_D)_m (X | r₁₂ | μ ν).
// Operator::breit_gauge_op has the 8 SO(3)-adapted components that are
// independent: V_x, V_y, V_z and the symmetric traceless part of W,
//   W_xx - W_yy, 2 W_zz - W_xx - W_yy, W_xy + W_yx, W_xz + W_zx, W_yz + W_zy.
// W is traceless, and its antisymmetric part follows from V and the
// integrals C_n = ∂_{D,n} (X | 1/r₁₂ | μ ν) of Operator::coulomb_op:
//   Σ_jm ε_njm W_jm = V_n - 2 C_n     (since ∇² r₁₂ = 2/r₁₂).
// The reference is
//   R[j][i][k] = ∂_{A,j} ∂_{A,i} ∂_{D,k} (X | r₁₂ | μ ν)
//              = ( (∂_{A,i} X) (r₁ - r₂)_j | 1/r₁₂ | μ ∂_{D,k} ν ),
// with (r₁ - r₂)_j = (r₁ - A)_j - (r₂ - C)_j + (A - C)_j.
#if LIBINT2_TASK_EXISTS_3breit_gauge_op
TEST_CASE("breit_gauge_op 3-center integrals", "[engine][2-body]") {
  // fitting shells: s, p and d, contracted and uncontracted
  std::vector<Shell> fit{
      Shell{{2.1, 0.6}, {{0, false, {0.4, 0.7}}}, {{0.0, 0.0, 0.0}}},
      Shell{{1.3}, {{1, false, {1.0}}}, {{0.0, 0.0, 0.0}}},
      Shell{{0.9}, {{2, false, {1.0}}}, {{0.0, 0.0, 0.0}}},
  };
  // AO shells on 2 other centers, and one on the center of the fitting shells
  std::vector<Shell> obs{
      Shell{{1.9}, {{0, false, {1.0}}}, {{0.4, -0.3, 0.6}}},
      Shell{{1.0, 0.3}, {{1, false, {0.9, 0.3}}}, {{0.4, -0.3, 0.6}}},
      Shell{{1.1}, {{2, false, {1.0}}}, {{-0.5, 0.8, 0.2}}},
      Shell{{0.7}, {{1, false, {1.0}}}, {{0.0, 0.0, 0.0}}},
  };
  const auto max_nprim =
      std::max(libint2::max_nprim(fit), libint2::max_nprim(obs));
  const auto max_l = std::max(libint2::max_l(fit), libint2::max_l(obs));

  Engine engine;
  try {
    engine = Engine(Operator::breit_gauge_op, max_nprim, max_l);
  } catch (Engine::lmax_exceeded &) {  // skip the test if lmax exceeded
    return;
  }
  REQUIRE(engine.braket() == BraKet::xs_xx);
  const auto &buf = engine.results();
#if LIBINT2_TASK_EXISTS_3coulomb_op
  // for the antisymmetric part of W, which is not a component
  Engine coulomb_op_engine(Operator::coulomb_op, max_nprim, max_l);
  REQUIRE(coulomb_op_engine.braket() == BraKet::xs_xx);
  const auto &coulomb_op_buf = coulomb_op_engine.results();
#endif

  // (fitting shell | AO shell, AO shell): every shell type in every
  // position, σ·p on either center of a 2-center pair, and 1-center cases
  const std::vector<std::array<int, 3>> triplets{
      {0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 2}, {0, 2, 1}, {0, 3, 3},
      {1, 0, 0}, {1, 1, 1}, {1, 0, 2}, {1, 3, 0}, {1, 2, 3}, {2, 0, 0},
      {2, 1, 0}, {2, 0, 1}, {2, 3, 1}, {2, 2, 2}};
  for (const auto &t : triplets) {
    const auto &X = fit[t[0]];
    const auto &mu = obs[t[1]];
    const auto &nu = obs[t[2]];
    engine.compute(X, mu, nu);
#if LIBINT2_TASK_EXISTS_3coulomb_op
    coulomb_op_engine.compute(X, mu, nu);
#endif

    ref_real Aref[3], Cref[3], Dref[3];
    for (int k = 0; k < 3; ++k) {
      Aref[k] = X.O[k];
      Cref[k] = mu.O[k];
      Dref[k] = nu.O[k];
    }

    int idx = 0;

    int l0, m0, n0;
    LIBINT2_FOR_CART(l0, m0, n0, X.contr[0].l)

    int l1, m1, n1;
    LIBINT2_FOR_CART(l1, m1, n1, mu.contr[0].l)

    int l2, m2, n2;
    LIBINT2_FOR_CART(l2, m2, n2, nu.contr[0].l)

    {
      const prim_expansion x{{1, {{l0, m0, n0}}}};
      const prim_expansion c{{1, {{l1, m1, n1}}}};
      const prim_expansion d{{1, {{l2, m2, n2}}}};
      // R[j][i][k] = ∂_{A,j} ∂_{A,i} ∂_{D,k} (X | r12 | μ ν)
      ref_real R[3][3][3];
      for (auto &Rj : R)
        for (auto &Rji : Rj)
          for (auto &Rjik : Rji) Rjik = 0;
      for (uint p0 = 0; p0 < X.nprim(); p0++) {
        for (uint p1 = 0; p1 < mu.nprim(); p1++) {
          for (uint p2 = 0; p2 < nu.nprim(); p2++) {
            const ref_real alpha0 = X.alpha[p0];
            const ref_real alpha1 = mu.alpha[p1];
            const ref_real alpha2 = nu.alpha[p2];
            const ref_real c012 = ref_real(X.contr[0].coeff[p0]) *
                                  mu.contr[0].coeff[p1] * nu.contr[0].coeff[p2];
            for (int i = 0; i != 3; ++i) {
              const auto dx = dcenter(x, i, alpha0);
              for (int k = 0; k != 3; ++k) {
                const auto dd = dcenter(d, k, alpha2);
                const ref_real base =
                    coulomb(dx, alpha0, Aref, unit_function, 0, Aref, c, alpha1,
                            Cref, dd, alpha2, Dref);
                for (int j = 0; j != 3; ++j) {
                  R[j][i][k] +=
                      c012 *
                      (coulomb(raise(dx, j), alpha0, Aref, unit_function, 0,
                               Aref, c, alpha1, Cref, dd, alpha2, Dref) -
                       coulomb(dx, alpha0, Aref, unit_function, 0, Aref,
                               raise(c, j), alpha1, Cref, dd, alpha2, Dref) +
                       (Aref[j] - Cref[j]) * base);
                }
              }
            }
          }
        }
      }

      // the reference must be symmetric with respect to the 2 derivatives
      // of X
      for (int j = 0; j != 3; ++j)
        for (int i = 0; i != j; ++i)
          for (int k = 0; k != 3; ++k)
            REQUIRE(!deviates(R[j][i][k], static_cast<double>(R[i][j][k]),
                              "reference symmetry", t[0], t[1], idx));

      // V_j = Σ_i R[j][i][i], W_jm = Σ_ik ε_mik R[j][i][k]
      ref_real V[3], W[3][3];
      for (int j = 0; j != 3; ++j) {
        V[j] = R[j][0][0] + R[j][1][1] + R[j][2][2];
        W[j][0] = R[j][1][2] - R[j][2][1];
        W[j][1] = R[j][2][0] - R[j][0][2];
        W[j][2] = R[j][0][1] - R[j][1][0];
      }
      // W is traceless
      REQUIRE(!deviates(W[0][0] + W[1][1], static_cast<double>(-W[2][2]),
                        "reference trace", t[0], t[1], idx));

      const ref_real ref[8] = {V[0],
                               V[1],
                               V[2],
                               W[0][0] - W[1][1],
                               2 * W[2][2] - W[0][0] - W[1][1],
                               W[0][1] + W[1][0],
                               W[0][2] + W[2][0],
                               W[1][2] + W[2][1]};
      for (int c = 0; c != 8; ++c) {
        const auto *set = buf[c];
        REQUIRE(set != nullptr);
        REQUIRE(!deviates(ref[c], set[idx], "breit_gauge_op", c,
                          100 * t[0] + 10 * t[1] + t[2], idx));
      }

#if LIBINT2_TASK_EXISTS_3coulomb_op
      // the antisymmetric part of W from V and Operator::coulomb_op
      const ref_real antisym[3] = {W[1][2] - W[2][1], W[2][0] - W[0][2],
                                   W[0][1] - W[1][0]};
      for (int n = 0; n != 3; ++n) {
        REQUIRE(coulomb_op_buf[n] != nullptr);
        REQUIRE(!deviates(antisym[n], buf[n][idx] - 2 * coulomb_op_buf[n][idx],
                          "breit_gauge_op, antisymmetric part", n,
                          100 * t[0] + 10 * t[1] + t[2], idx));
      }
#endif
    }
    ++idx;
    LIBINT2_END_FOR_CART
    LIBINT2_END_FOR_CART
    LIBINT2_END_FOR_CART
  }
}
#endif  // LIBINT2_TASK_EXISTS_3breit_gauge_op

// Recorded reference of Operator::breit_gauge_op for every class of shell
// triplets (fitting shell s to h | orbital shells s to d), in
// breit_gauge_op_ref.h.
//
// How the recorded numbers were obtained. They come neither from the kernel
// that they test nor from another program. Every component is a combination
// (see the test case above) of
//   ∂_{A,j} [(σ·∇_A)(σ·∇_D)]_q (X | r₁₂ | μ ν)
//     = Σ_{ik} P^q_{ik} ( ∂_{A,j} ∂_{A,i} X | r₁₂ | μ ∂_{D,k} ν ),
// P^0_{ik} = δ_ik (that is V_j), P^m_{ik} = ε_mik (that is W_jm), and the
// derivative of a primitive Cartesian Gaussian with respect to its center is
// a combination of Cartesian
// Gaussians with the angular momentum raised and lowered by 1,
//   ∂_{A,x} x_A^n exp(-ζ r_A²) = (2ζ x_A^{n+1} - n x_A^{n-1}) exp(-ζ r_A²).
// So the reference is assembled from plain, underived 3-center integrals of
// Operator::r12 over unnormalized Cartesian Gaussians, with the angular
// momentum of X shifted by -2, 0, +2 and that of ν by -1, +1, followed by the
// normalization and the transformation to the functions of the shells:
// breit_gauge_op_from_r12() below. No generated code of the kernel is
// involved, only the recurrences of the plain 3-center ERIs and the core
// integrals of Operator::r12, which have a test of their own ("r12
// integrals" in test-2body.cc).
//
// The hidden test case "record the reference of breit_gauge_op" prints the
// table. It needs a library with the plain 3-center ERIs up to angular
// momentum 7 for the fitting shell and 3 for the orbital shells
// (-DLIBINT2_ENABLE_ERI3=0 -DLIBINT2_ERI3_MAX_AM=7 -DLIBINT2_MAX_AM=3):
//   unit_tests-libint2 "[breit-gauge-record]"
// The numbers were recorded on 2026-12-30. For fitting shells s to d the
// kernel also agrees with the reference of the test case above, which is
// computed from Coulomb integrals only; and when the numbers were recorded,
// the same assembly applied to 4-center integrals agreed to 13 digits with
// the gauge integrals of libcint (int2e_gauge_r1_* and int2e_gauge_r2_*
// together with int2e_ssp1ssp2 etc., spinor integrals, through PySCF 2.15).
//
// To keep the table small, what is recorded for each of the 8 components of
// a shell triplet is not the shell set but 2 weighted sums of its elements.
// A weight is a product of 1 factor per function, and the factor is defined
// by the quantum numbers of the function (ref_weights()), so that the sums do
// not depend on the ordering of the functions within a shell.
namespace {

/// the shells of the recorded reference: fitting shell on 1 center, orbital
/// shells on 2 other centers, all primitive; d and higher are solid harmonics
Shell ref_fitting_shell(int l) {
  return Shell{{0.6 + 0.25 * l}, {{l, l > 1, {1.0}}}, {{0.3, -0.1, 0.2}}};
}
Shell ref_orbital_shell(int which, int l) {
  if (which == 0)
    return Shell{{1.1 + 0.4 * l}, {{l, l > 1, {1.0}}}, {{-0.4, 0.5, 0.1}}};
  return Shell{{0.7 + 0.3 * l}, {{l, l > 1, {1.0}}}, {{0.2, 0.3, -0.6}}};
}
const int ref_lmax_fitting = 5;
const int ref_lmax_orbital = 2;

/// @return 1 weight per function of @p shell, defined by the quantum numbers
/// of the function: the exponents (i, j, k) of x, y, z of a Cartesian
/// Gaussian, or m of a solid harmonic
std::vector<double> ref_weights(const Shell &shell, int set) {
  const int l = shell.contr[0].l;
  std::vector<double> weights(shell.size());
  if (shell.contr[0].pure) {
    for (int m = -l; m <= l; ++m)
      weights[libint2::INT_SOLIDHARMINDEX(libint2::solid_harmonics_ordering(),
                                          l, m)] =
          set == 0 ? std::cos(0.7 + 1.3 * m)
                   : std::sin(1.1 + 0.9 * m + 0.4 * l);
  } else {
    int i, j, k;
    int idx = 0;
    LIBINT2_FOR_CART(i, j, k, l)
    weights[idx] = set == 0 ? std::cos(0.3 + 1.1 * i + 2.3 * j + 3.1 * k)
                            : std::sin(0.5 + 0.7 * i + 1.9 * j + 2.9 * k);
    ++idx;
    LIBINT2_END_FOR_CART
  }
  return weights;
}

/// @return the 2 weighted sums of the elements of the shell set @p set of
/// (X | mu nu), and in @p scale the sum of their absolute values
std::array<double, 2> ref_weighted_sums(const double *set, const Shell &X,
                                        const Shell &mu, const Shell &nu,
                                        double &scale) {
  std::array<double, 2> sums{{0.0, 0.0}};
  scale = 0;
  const auto n0 = X.size(), n1 = mu.size(), n2 = nu.size();
  for (int w = 0; w != 2; ++w) {
    const auto w0 = ref_weights(X, w), w1 = ref_weights(mu, w),
               w2 = ref_weights(nu, w);
    for (size_t i0 = 0, i = 0; i0 != n0; ++i0)
      for (size_t i1 = 0; i1 != n1; ++i1)
        for (size_t i2 = 0; i2 != n2; ++i2, ++i) {
          sums[w] += w0[i0] * w1[i1] * w2[i2] * set[i];
          if (w == 0) scale += std::abs(set[i]);
        }
  }
  return sums;
}

}  // namespace

#if LIBINT2_TASK_EXISTS_3breit_gauge_op
TEST_CASE("breit_gauge_op 3-center integrals vs recorded reference",
          "[engine][2-body]") {
  const int lmax_fit =
      std::min(ref_lmax_fitting, LIBINT2_MAX_AM_3breit_gauge_op);
  const int lmax_ao = std::min(ref_lmax_orbital, LIBINT2_MAX_AM_default);
  Engine engine(Operator::breit_gauge_op, 1, std::max(lmax_fit, lmax_ao), 0,
                std::numeric_limits<double>::epsilon(),
                libint2::default_params(Operator::breit_gauge_op),
                BraKet::xs_xx);
  int nclasses = 0;
  for (const auto &ref : libint2::unit::breit_gauge_op_ref) {
    if (ref.l[0] > lmax_fit || ref.l[1] > lmax_ao || ref.l[2] > lmax_ao)
      continue;
    const auto X = ref_fitting_shell(ref.l[0]);
    const auto mu = ref_orbital_shell(0, ref.l[1]);
    const auto nu = ref_orbital_shell(1, ref.l[2]);
    const auto &buf = engine.compute(X, mu, nu);
    for (int c = 0; c != 8; ++c) {
      REQUIRE(buf[c] != nullptr);
      double scale;
      const auto sums = ref_weighted_sums(buf[c], X, mu, nu, scale);
      for (int w = 0; w != 2; ++w) {
        INFO("(" << ref.l[0] << "|" << ref.l[1] << " " << ref.l[2]
                 << ") component " << c << " sum " << w << ": recorded "
                 << ref.sum[c][w] << ", libint " << sums[w] << ", scale "
                 << scale);
        REQUIRE(std::abs(sums[w] - ref.sum[c][w]) <= 1e-9 * scale + 1e-12);
      }
    }
    ++nclasses;
  }
  // every class that this library supports has a recorded reference
  REQUIRE(nclasses == (lmax_fit + 1) * (lmax_ao + 1) * (lmax_ao + 1));
}
#endif  // LIBINT2_TASK_EXISTS_3breit_gauge_op

#if defined(LIBINT2_SUPPORT_ERI3)
namespace {

/// @return the exponents of x, y, z of the Cartesian Gaussians of a shell of
/// angular momentum @p l, in the order of Libint
std::vector<std::array<int, 3>> cartesian_quanta(int l) {
  std::vector<std::array<int, 3>> result;
  int i, j, k;
  LIBINT2_FOR_CART(i, j, k, l)
  result.push_back({{i, j, k}});
  LIBINT2_END_FOR_CART
  return result;
}

/// @return the functions of @p shell in terms of the Cartesian Gaussians of
/// its angular momentum, row-major (function, Cartesian Gaussian)
std::vector<double> functions_from_cartesians(const Shell &shell) {
  const int l = shell.contr[0].l;
  const size_t nc = (l + 1) * (l + 2) / 2;
  std::vector<double> identity(nc * nc, 0.0);
  for (size_t c = 0; c != nc; ++c) identity[c * nc + c] = 1;
  if (!shell.contr[0].pure) return identity;
  std::vector<double> result((2 * l + 1) * nc);
  libint2::solidharmonics::transform_first(l, nc, identity.data(),
                                           result.data());
  return result;
}

/// @return the 8 components of Operator::breit_gauge_op for the primitive
/// shells (X | mu nu), from the integrals of Operator::r12 over Cartesian
/// Gaussians with shifted angular momenta (see above)
std::vector<std::vector<double>> breit_gauge_op_from_r12(Engine &r12,
                                                         const Shell &X,
                                                         const Shell &mu,
                                                         const Shell &nu) {
  const int l0 = X.contr[0].l, l1 = mu.contr[0].l, l2 = nu.contr[0].l;
  const ref_real zeta = X.alpha[0], beta = nu.alpha[0];
  const auto q0 = cartesian_quanta(l0), q2 = cartesian_quanta(l2);
  const size_t nc0 = q0.size(), nc1 = (l1 + 1) * (l1 + 2) / 2, nc2 = q2.size();
  auto degree = [](const prim_term &t) { return t.q[0] + t.q[1] + t.q[2]; };
  auto index_of = [](int l) {
    std::map<std::array<int, 3>, size_t> index;
    size_t i = 0;
    for (const auto &q : cartesian_quanta(l)) index[q] = i++;
    return index;
  };

  // R[j][i][k] = ∂_{A,j} ∂_{A,i} ∂_{D,k} (X | r12 | μ ν) over unnormalized
  // Cartesian Gaussians
  std::vector<double> R(27 * nc0 * nc1 * nc2, 0.0);
  for (int dl0 = -2; dl0 <= 2; dl0 += 2)
    for (int dl2 = -1; dl2 <= 1; dl2 += 2) {
      if (l0 + dl0 < 0 || l2 + dl2 < 0) continue;
      const Shell Xs{{X.alpha[0]}, {{l0 + dl0, false, {1.0}}}, X.O, false};
      const Shell mus{{mu.alpha[0]}, {{l1, false, {1.0}}}, mu.O, false};
      const Shell nus{{nu.alpha[0]}, {{l2 + dl2, false, {1.0}}}, nu.O, false};
      const auto idx0 = index_of(l0 + dl0), idx2 = index_of(l2 + dl2);
      const size_t ns2 = idx2.size();
      const auto &buf = r12.compute(Xs, mus, nus);
      REQUIRE(buf[0] != nullptr);
      for (size_t a = 0; a != nc0; ++a)
        for (int j = 0; j != 3; ++j)
          for (int i = 0; i != 3; ++i) {
            const auto ddx =
                dcenter(dcenter(prim_expansion{{1, q0[a]}}, i, zeta), j, zeta);
            for (size_t b = 0; b != nc2; ++b)
              for (int k = 0; k != 3; ++k) {
                const auto dnu = dcenter(prim_expansion{{1, q2[b]}}, k, beta);
                for (const auto &tx : ddx) {
                  if (degree(tx) != l0 + dl0) continue;
                  for (const auto &tn : dnu) {
                    if (degree(tn) != l2 + dl2) continue;
                    const double coef = static_cast<double>(tx.coef * tn.coef);
                    const size_t s0 = idx0.at(tx.q), s2 = idx2.at(tn.q);
                    for (size_t c = 0; c != nc1; ++c)
                      R[((((j * 3 + i) * 3 + k) * nc0 + a) * nc1 + c) * nc2 +
                        b] += coef * buf[0][(s0 * nc1 + c) * ns2 + s2];
                  }
                }
              }
          }
    }

  // normalization, the functions of the shells, and the 4 Pauli components
  const auto t0 = functions_from_cartesians(X),
             t1 = functions_from_cartesians(mu),
             t2 = functions_from_cartesians(nu);
  const double norm =
      X.contr[0].coeff[0] * mu.contr[0].coeff[0] * nu.contr[0].coeff[0];
  const size_t n0 = X.size(), n1 = mu.size(), n2 = nu.size();
  struct pauli_term {
    int coef, i, k;
  };
  const std::vector<pauli_term> pauli[4] = {{{1, 0, 0}, {1, 1, 1}, {1, 2, 2}},
                                            {{1, 1, 2}, {-1, 2, 1}},
                                            {{1, 2, 0}, {-1, 0, 2}},
                                            {{1, 0, 1}, {-1, 1, 0}}};
  // Q[4 j] = V_j, Q[4 j + m + 1] = W_jm
  std::vector<std::vector<double>> Q(12, std::vector<double>(n0 * n1 * n2, 0));
  for (int j = 0; j != 3; ++j)
    for (int q = 0; q != 4; ++q)
      for (const auto &term : pauli[q]) {
        const double *Rjik =
            &R[((j * 3 + term.i) * 3 + term.k) * nc0 * nc1 * nc2];
        for (size_t m0 = 0; m0 != n0; ++m0)
          for (size_t a = 0; a != nc0; ++a) {
            if (t0[m0 * nc0 + a] == 0) continue;
            for (size_t m1 = 0; m1 != n1; ++m1)
              for (size_t c = 0; c != nc1; ++c) {
                if (t1[m1 * nc1 + c] == 0) continue;
                for (size_t m2 = 0; m2 != n2; ++m2)
                  for (size_t b = 0; b != nc2; ++b)
                    Q[4 * j + q][(m0 * n1 + m1) * n2 + m2] +=
                        norm * term.coef * t0[m0 * nc0 + a] * t1[m1 * nc1 + c] *
                        t2[m2 * nc2 + b] * Rjik[(a * nc1 + c) * nc2 + b];
              }
          }
      }
  std::vector<std::vector<double>> G(8, std::vector<double>(n0 * n1 * n2));
  for (size_t e = 0; e != n0 * n1 * n2; ++e) {
    auto W = [&Q, e](int j, int m) { return Q[4 * j + m + 1][e]; };
    for (int j = 0; j != 3; ++j) G[j][e] = Q[4 * j][e];
    G[3][e] = W(0, 0) - W(1, 1);
    G[4][e] = 2 * W(2, 2) - W(0, 0) - W(1, 1);
    G[5][e] = W(0, 1) + W(1, 0);
    G[6][e] = W(0, 2) + W(2, 0);
    G[7][e] = W(1, 2) + W(2, 1);
  }
  return G;
}

}  // namespace

TEST_CASE("record the reference of breit_gauge_op", "[.breit-gauge-record]") {
  // X is raised by 2 and ν by 1
  const int lmax_fit = std::min(ref_lmax_fitting, LIBINT2_MAX_AM_3eri - 2);
  const int lmax_ao = std::min(ref_lmax_orbital, LIBINT2_MAX_AM_default - 1);
  REQUIRE(lmax_fit >= 0);
  REQUIRE(lmax_ao >= 0);
  Engine r12(Operator::r12, 1, std::max(lmax_fit + 2, lmax_ao + 1), 0,
             std::numeric_limits<double>::epsilon(),
             libint2::default_params(Operator::r12), BraKet::xs_xx);
  for (int l0 = 0; l0 <= lmax_fit; ++l0)
    for (int l1 = 0; l1 <= lmax_ao; ++l1)
      for (int l2 = 0; l2 <= lmax_ao; ++l2) {
        const auto X = ref_fitting_shell(l0);
        const auto mu = ref_orbital_shell(0, l1);
        const auto nu = ref_orbital_shell(1, l2);
        const auto G = breit_gauge_op_from_r12(r12, X, mu, nu);
        std::printf("    {{%d, %d, %d},\n     {", l0, l1, l2);
        for (int c = 0; c != 8; ++c) {
          double scale;
          const auto sums = ref_weighted_sums(G[c].data(), X, mu, nu, scale);
          std::printf("%s{%.15e, %.15e}%s",
                      c % 2 == 0 && c != 0 ? "      " : "", sums[0], sums[1],
                      c == 7  ? "}},\n"
                      : c % 2 ? ",\n"
                              : ", ");
        }
      }
}
#endif  // LIBINT2_SUPPORT_ERI3

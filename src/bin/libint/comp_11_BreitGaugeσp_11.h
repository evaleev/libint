/*
 *  Copyright (C) 2004-2026 Edward F. Valeev
 *
 *  This file is part of Libint compiler.
 *
 *  Libint compiler is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Libint compiler is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Libint compiler.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#ifndef LIBINT_COMP_11_BREITGAUGEΣP_11_H
#define LIBINT_COMP_11_BREITGAUGEΣP_11_H

#include <dims.h>
#include <entity.h>
#include <gaussoper.h>
#include <generic_rr.h>
#include <rkb_fold_codegen.h>
#include <task.h>
#include <twoprep_11_11.h>

#include <stdexcept>

namespace libint2 {

/**
 * Computes the 3-center integrals of the gauge part of the Breit interaction,
 * g = -(1/2) (α₁·∇₁)(α₂·∇₂) r₁₂, between a fitting function P and the pair
 * c σ (σ·p d), in the 8 SO(3)-adapted components of BreitGaugeσp_Descr. Since
 * ∇₁ and ∇₂ act on the kernel only, the integrals are 3rd geometric
 * derivatives of the integral of the kernel r₁₂: every component is a linear
 * combination of the TwoPRep integrals
 *   R_{ab,k} = ∂_{P,a} ∂_{P,b} ∂_{d,k} (P | r₁₂ | c d),
 * in which P carries 2 derivative quanta and d carries 1. The children are
 * plain TwoPRep integrals, hence the usual Obara-Saika and derivative
 * relations apply; the kernel is selected at run time by the core integrals
 * (those of r₁₂ rather than 1/r₁₂, see Operator::breit_gauge_op in engine.h).
 *
 * The fitting function is the function of electron 1 that is not the unit
 * function: a (bra1) for the standard shell set, b (ket1) for the ORCA one.
 * @tparam F basis function type. valid choices are CGShell or CGF
 */
template <typename F>
class CR_11_BreitGaugeσp_11 : public GenericRecurrenceRelation<
                             CR_11_BreitGaugeσp_11<F>, F,
                             GenIntegralSet_11_11<F, BreitGaugeσpOper, mType>> {
 public:
  typedef CR_11_BreitGaugeσp_11<F> ThisType;
  typedef F BasisFunctionType;
  typedef BreitGaugeσpOper OperType;
  typedef GenIntegralSet_11_11<F, BreitGaugeσpOper, mType> TargetType;
  typedef GenericRecurrenceRelation<ThisType, BasisFunctionType, TargetType>
      ParentType;
  friend class GenericRecurrenceRelation<ThisType, BasisFunctionType,
                                         TargetType>;
  // children_.reserve() hint only (see generic_rr.h): no component combines
  // more than 4 derivative integrals
  static const unsigned int max_nchildren = 4;

  using ParentType::Instance;

  static bool directional() { return false; }

 private:
  using ParentType::is_simple;
  using ParentType::target_;
  using ParentType::RecurrenceRelation::expr_;
  using ParentType::RecurrenceRelation::nflops_;

  /// Constructor is private, used by Instance that maintains
  /// registry of these objects
  CR_11_BreitGaugeσp_11(const std::shared_ptr<TargetType>&, unsigned int = 0);

  static std::string descr() { return "CR"; }

  /// The terms of a component in the integrals R_{ab,k} (see above), with
  ///   V_j  = Σ_i R_{ji,i},
  ///   W_jm = Σ_ab ε_mab R_{ja,b}
  /// and like terms combined, since R_{ab,k} = R_{ba,k} is one child: e.g.
  /// 2 W_zz - W_xx - W_yy = 3 W_zz = 3 R_{xz,y} - 3 R_{yz,x} because W is
  /// traceless. The constructor (the children) and generate_code() (the
  /// element-wise expression) are both driven by this table, so they cannot
  /// disagree.
  /// @param fit the position of the fitting function: 0 (a) or 1 (b)
  static RKBFoldTerms fold_terms(int component, int fit) {
    if (fit != 0 && fit != 1)
      throw std::runtime_error(
          "CR_11_BreitGaugeσp_11: invalid position of the fitting function " +
          std::to_string(fit));
    constexpr int x = 0;
    constexpr int y = 1;
    constexpr int z = 2;
    // coef * R_{ab,k}
    auto R = [fit](int coef, int a, int b, int k) {
      RKBFoldTerm term{coef, {{-1, -1, -1, k}}};
      term.deriv[fit] = a;
      term.deriv2[fit] = b;
      return term;
    };
    switch (component) {
      case BreitGaugeσp_Descr::VectorX:
        return {R(1, x, x, x), R(1, x, y, y), R(1, x, z, z)};
      case BreitGaugeσp_Descr::VectorY:
        return {R(1, x, y, x), R(1, y, y, y), R(1, y, z, z)};
      case BreitGaugeσp_Descr::VectorZ:
        return {R(1, x, z, x), R(1, y, z, y), R(1, z, z, z)};
      case BreitGaugeσp_Descr::SymTLDiagA:  // W_xx - W_yy
        return {R(2, x, y, z), R(-1, x, z, y), R(-1, y, z, x)};
      case BreitGaugeσp_Descr::SymTLDiagB:  // 2 W_zz - W_xx - W_yy
        return {R(3, x, z, y), R(-3, y, z, x)};
      case BreitGaugeσp_Descr::SymTLOffXY:  // W_xy + W_yx
        return {R(1, x, z, x), R(-1, x, x, z), R(1, y, y, z), R(-1, y, z, y)};
      case BreitGaugeσp_Descr::SymTLOffXZ:  // W_xz + W_zx
        return {R(1, x, x, y), R(-1, x, y, x), R(1, y, z, z), R(-1, z, z, y)};
      case BreitGaugeσp_Descr::SymTLOffYZ:  // W_yz + W_zy
        return {R(1, x, y, y), R(-1, y, y, x), R(1, z, z, x), R(-1, x, z, z)};
      default:
        throw std::runtime_error("CR_11_BreitGaugeσp_11: invalid component " +
                                 std::to_string(component));
    }
  }

  /// @return the position of the fitting function of @p integral : 0 (a) or
  /// 1 (b)
  /// @throw std::logic_error unless exactly one of a and b is the unit
  /// function, i.e. unless @p integral is a 3-center integral with the
  /// fitting function as electron 1
  static int fit_position(const TargetType& integral) {
    const bool a_is_unit = integral.bra(0, 0).is_unit();
    const bool b_is_unit = integral.ket(0, 0).is_unit();
    if (a_is_unit == b_is_unit)
      throw std::logic_error(
          "CR_11_BreitGaugeσp_11: defined for 3-center integrals only, with the "
          "fitting and the unit function as the functions of electron 1");
    return a_is_unit ? 1 : 0;
  }

  // --- Code sharing overrides ---
  // All shell sets with the same component share one function (the
  // element-wise fold does not depend on the spectator dimensions, nor on
  // the position of the fitting function).

  std::string generate_label() const override {
    return "CR_BreitGaugeop_" +
           std::to_string(target_->oper()->descr().component_index());
  }

  std::string spfunction_call(
      const std::shared_ptr<CodeContext>& context,
      const std::shared_ptr<ImplicitDimensions>& dims) const override {
    return rkb_fold_spfunction_call(*this, target_, context);
  }

  std::shared_ptr<ImplicitDimensions> adapt_dims_(
      const std::shared_ptr<ImplicitDimensions>& dims) const override {
    return rkb_fold_adapt_dims(dims);
  }

  /// emits the element-wise fold of the children, e.g.
  /// target = src0 + src1 + src2 for the scalar components
  void generate_code(const std::shared_ptr<CodeContext>& context,
                     const std::shared_ptr<ImplicitDimensions>& dims,
                     const std::string& funcname, std::ostream& decl,
                     std::ostream& def) override {
    rkb_fold_generate_code_from_terms(
        *this,
        fold_terms(target_->oper()->descr().component_index(),
                   fit_position(*target_)),
        "CR_11_BreitGaugeσp_11", context, dims, funcname, decl, def);
  }
};

template <typename F>
CR_11_BreitGaugeσp_11<F>::CR_11_BreitGaugeσp_11(const std::shared_ptr<TargetType>& Tint,
                                      unsigned int)
    : ParentType(Tint, 0) {
  assert(Tint->num_func_bra(/* particle */ 0) == 1);
  assert(Tint->num_func_bra(/* particle */ 1) == 1);
  assert(Tint->num_func_ket(/* particle */ 0) == 1);
  assert(Tint->num_func_ket(/* particle */ 1) == 1);

  F a(Tint->bra(0, 0));
  F b(Tint->ket(0, 0));
  F c(Tint->bra(1, 0));
  F d(Tint->ket(1, 0));

  if (a.contracted() || b.contracted() || c.contracted() || d.contracted())
    return;

  ChildFactory<ThisType,
               GenIntegralSet_11_11<BasisFunctionType, TwoPRep, mType>>
      factory(this);
  rkb_fold_make_children(factory, a, b, c, d,
                         fold_terms(Tint->oper()->descr().component_index(),
                                    fit_position(*Tint)),
                         is_simple(), expr_, nflops_);

}  // CR_11_BreitGaugeσp_11<F>::CR_11_BreitGaugeσp_11

}  // namespace libint2

#endif  // LIBINT_COMP_11_BREITGAUGEΣP_11_H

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
 * c σ (σ·p d) (see BreitGaugeσp_Descr). Since ∇₁ and ∇₂ act on the kernel only,
 * the integral is a 3rd geometric derivative of the integral of the kernel
 * r₁₂: with translational invariance component 4 j + q is
 * ∂_{P,j} [(σ·∇_P)(σ·∇_D)]_q (P | r₁₂ | c d), i.e. a linear combination of
 * TwoPRep integrals in which P carries 2 derivative quanta and d carries 1.
 * The children are plain TwoPRep integrals, hence the usual Obara-Saika and
 * derivative relations apply; the kernel is selected at run time by the core
 * integrals (those of r₁₂ rather than 1/r₁₂, see Operator::breit_gauge_op in
 * engine.h).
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
  // children_.reserve() hint only (see generic_rr.h): the scalar components
  // sum 3 derivative integrals, the cross-product components 2
  static const unsigned int max_nchildren = 3;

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

  /// The terms of component 4 j + q: the derivative in direction j of the
  /// fitting function, times the terms of Pauli component q of
  /// (σ·∇_P)(σ·∇_d) (see rkb_fold_pair_terms). The constructor (the children)
  /// and generate_code() (the element-wise expression) are both driven by
  /// this table, so they cannot disagree.
  /// @param fit the position of the fitting function: 0 (a) or 1 (b)
  static RKBFoldTerms fold_terms(int component, int fit) {
    if (component < 0 || component > 11)
      throw std::runtime_error("CR_11_BreitGaugeσp_11: invalid component " +
                               std::to_string(component));
    if (fit != 0 && fit != 1)
      throw std::runtime_error(
          "CR_11_BreitGaugeσp_11: invalid position of the fitting function " +
          std::to_string(fit));
    const int j = component / 4;
    RKBFoldTerms terms;
    for (const auto& p : rkb_fold_pair_terms(component % 4)) {
      RKBFoldTerm term{p.coef, {{-1, -1, -1, p.j}}};
      term.deriv[fit] = p.i;
      term.deriv2[fit] = j;
      terms.push_back(term);
    }
    return terms;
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

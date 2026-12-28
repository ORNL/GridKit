/**
 * @file IeeestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEST stabilizer model.
 *
 * See the model notes in `GridKit/Model/Controller/README.md`.
 */

#pragma once

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Ieeest/Ieeest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Ieeest<real_type>::Ieeest(const data_type& data)
      {
        using ParameterT = IeeestParameters;

        const ParameterReader reader(data, "Ieeest");

        A1_     = reader.readReal(ParameterT::A1).value_or(A1_);
        A2_     = reader.readReal(ParameterT::A2).value_or(A2_);
        A3_     = reader.readReal(ParameterT::A3).value_or(A3_);
        A4_     = reader.readReal(ParameterT::A4).value_or(A4_);
        A5_     = reader.readReal(ParameterT::A5).value_or(A5_);
        A6_     = reader.readReal(ParameterT::A6).value_or(A6_);
        T1_     = reader.readReal(ParameterT::T1).value_or(T1_);
        T2_     = reader.readReal(ParameterT::T2).value_or(T2_);
        T3_     = reader.readReal(ParameterT::T3).value_or(T3_);
        T4_     = reader.readReal(ParameterT::T4).value_or(T4_);
        T5_     = reader.readReal(ParameterT::T5).value_or(T5_);
        T6_     = reader.readReal(ParameterT::T6).value_or(T6_);
        Ks_     = reader.readReal(ParameterT::Ks).value_or(Ks_);
        Lsmin_  = reader.readReal(ParameterT::Lsmin).value_or(Lsmin_);
        Lsmax_  = reader.readReal(ParameterT::Lsmax).value_or(Lsmax_);
        Vcl_    = reader.readReal(ParameterT::Vcl).value_or(Vcl_);
        Vcu_    = reader.readReal(ParameterT::Vcu).value_or(Vcu_);
        Tdelay_ = reader.readReal(ParameterT::Tdelay).value_or(Tdelay_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Ieeest<real_type>::setDerivedParameters()
      {
        a1_ = A1_ + A3_;
        a2_ = A2_ + A4_ + A1_ * A3_;
        a3_ = A1_ * A4_ + A2_ * A3_;
        a4_ = A2_ * A4_;

        // Precompute masks and safe inverse coefficients so the residual stays branch-free.
        use_notch_    = static_cast<RealT>(a2_ != ZERO<RealT> || a3_ != ZERO<RealT> || a4_ != ZERO<RealT>);
        bypass_notch_ = ONE<RealT> - use_notch_;

        use_4th_order_ = static_cast<RealT>(a4_ != ZERO<RealT>);
        use_3rd_order_ = static_cast<RealT>(a4_ == ZERO<RealT> && a3_ != ZERO<RealT>);
        use_2nd_order_ = static_cast<RealT>(a4_ == ZERO<RealT> && a3_ == ZERO<RealT> && a2_ != ZERO<RealT>);
        safe_inv_a4_   = use_4th_order_ / (a4_ + (ONE<RealT> - use_4th_order_));
        safe_inv_a3_   = use_3rd_order_ / (a3_ + (ONE<RealT> - use_3rd_order_));
        safe_inv_a2_   = use_2nd_order_ / (a2_ + (ONE<RealT> - use_2nd_order_));

        use_T2_block_    = static_cast<RealT>(T2_ != ZERO<RealT>);
        bypass_T2_block_ = ONE<RealT> - use_T2_block_;

        use_T4_block_    = static_cast<RealT>(T4_ != ZERO<RealT>);
        bypass_T4_block_ = ONE<RealT> - use_T4_block_;

        use_T6_block_    = static_cast<RealT>(T6_ != ZERO<RealT>);
        bypass_T6_block_ = ONE<RealT> - use_T6_block_;
      }

      template <typename real_type>
      ConfigurationChecks Ieeest<real_type>::verify() const
      {
        ConfigurationChecks checks("Ieeest");
        checks.check(use_notch_ == ONE<RealT> || a1_ == ZERO<RealT>, "A1 to A4 must not give a notch filter of first order");
        checks.check(Lsmin_ <= Lsmax_, "Lsmin must be less than or equal to Lsmax");
        checks.check(Vcl_ == ZERO<RealT> && Vcu_ == ZERO<RealT>, "Vcl and Vcu must be zero, since the input cutout is not supported");
        checks.check(Tdelay_ == ZERO<RealT>, "Tdelay must be zero, since the input delay is not supported");
        return checks;
      }

      /**
       * @brief Initialize Ieeest from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] output Limited stabilizer output.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Ieeest<real_type>::initialize(RealT* y, const RealT* w, RealT output) const
      {
        const RealT input = w[U];
        const RealT v7    = bypass_T6_block_ * Ks_ * input;

        y[X1]  = use_notch_ * input;
        y[X2]  = ZERO<RealT>;
        y[X3]  = ZERO<RealT>;
        y[X4]  = ZERO<RealT>;
        y[X5]  = input;
        y[X6]  = input;
        y[X7]  = input;
        y[V4]  = input;
        y[V5]  = input;
        y[V6]  = input;
        y[V7]  = v7;
        y[VSS] = output;

        return 0;
      }

      /**
       * @brief Evaluate the Ieeest equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Ieeest<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type x1    = y[X1];
        const value_type x2    = y[X2];
        const value_type x3    = y[X3];
        const value_type x4    = y[X4];
        const value_type x5    = y[X5];
        const value_type x6    = y[X6];
        const value_type x7    = y[X7];
        const value_type v4    = y[V4];
        const value_type v5    = y[V5];
        const value_type v6    = y[V6];
        const value_type v7    = y[V7];
        const value_type input = w[U];

        const value_type x2_rhs = (use_4th_order_ + use_3rd_order_) * x3 + use_2nd_order_ * (-x1 - a1_ * x2 + input) * safe_inv_a2_;
        const RealT      t2     = T2_ + bypass_T2_block_;
        const RealT      t4     = T4_ + bypass_T4_block_;
        const RealT      t6     = T6_ + bypass_T6_block_;

        f[X1]  = -yp[X1] + use_notch_ * x2;
        f[X2]  = -yp[X2] + x2_rhs;
        f[X3]  = -yp[X3] + use_4th_order_ * x4 + use_3rd_order_ * (-x1 - a1_ * x2 - a2_ * x3 + input) * safe_inv_a3_;
        f[X4]  = -yp[X4] + use_4th_order_ * (-x1 - a1_ * x2 - a2_ * x3 - a3_ * x4 + input) * safe_inv_a4_;
        f[X5]  = -use_T2_block_ * yp[X5] + (v4 - x5) / t2;
        f[X6]  = -use_T4_block_ * yp[X6] + (v5 - x6) / t4;
        f[X7]  = -use_T6_block_ * yp[X7] + (v6 - x7) / t6;
        f[V4]  = -v4 + bypass_notch_ * input + use_notch_ * (x1 + A5_ * x2 + A6_ * x2_rhs);
        f[V5]  = -v5 + use_T2_block_ * Math::leadlag(v4, x5, T1_, t2) + bypass_T2_block_ * v4;
        f[V6]  = -v6 + use_T4_block_ * Math::leadlag(v5, x6, T3_, t4) + bypass_T4_block_ * v5;
        f[V7]  = use_T6_block_ * (-T6_ * v7 + Ks_ * T5_ * (v6 - x7)) + bypass_T6_block_ * (Ks_ * v6 - v7);
        f[VSS] = -y[VSS] + Math::clamp(v7, Lsmin_, Lsmax_);

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

/**
 * @file Esst1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST1A exciter model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Esst1a/Esst1a.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Esst1a<real_type>::Esst1a(const data_type& data)
      {
        using ParameterT = Esst1aParameters;

        const ParameterReader reader(data, "Esst1a");

        UEL_   = reader.readInteger(ParameterT::UEL).value_or(UEL_);
        VOS_   = reader.readInteger(ParameterT::VOS).value_or(VOS_);
        Tr_    = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Vimax_ = reader.readReal(ParameterT::Vimax).value_or(Vimax_);
        Vimin_ = reader.readReal(ParameterT::Vimin).value_or(Vimin_);
        Tc_    = reader.readReal(ParameterT::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(ParameterT::Tb).value_or(Tb_);
        Tc1_   = reader.readReal(ParameterT::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(ParameterT::Tb1).value_or(Tb1_);
        Ka_    = reader.readReal(ParameterT::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Vamax_ = reader.readReal(ParameterT::Vamax).value_or(Vamax_);
        Vamin_ = reader.readReal(ParameterT::Vamin).value_or(Vamin_);
        Vrmax_ = reader.readReal(ParameterT::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(ParameterT::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readReal(ParameterT::Kc).value_or(Kc_);
        Kf_    = reader.readReal(ParameterT::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(ParameterT::Tf).value_or(Tf_);
        Klr_   = reader.readReal(ParameterT::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(ParameterT::Ilr).value_or(Ilr_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Esst1a<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Tb_ < TIME_CONSTANT_MINIMUM<RealT> || Tb1_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT> || Tf_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Esst1a: Tr, Tb, Tb1, Ta and Tf below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM<RealT>);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM<RealT>);

        uel_on_     = ZERO<RealT>;
        uel_in_on_  = ZERO<RealT>;
        uel_out_on_ = ZERO<RealT>;
        vs_on_      = ZERO<RealT>;
        vs_out_on_  = ZERO<RealT>;
        if (UEL_ == 1)
        {
          uel_on_ = ONE<RealT>;
        }
        if (UEL_ == 2)
        {
          uel_in_on_ = ONE<RealT>;
        }
        if (UEL_ == 3)
        {
          uel_out_on_ = ONE<RealT>;
        }
        if (VOS_ == 1)
        {
          vs_on_ = ONE<RealT>;
        }
        if (VOS_ == 2)
        {
          vs_out_on_ = ONE<RealT>;
        }
      }

      template <typename real_type>
      ConfigurationChecks Esst1a<real_type>::verify() const
      {
        ConfigurationChecks checks("Esst1a");
        checks.check(UEL_ <= 3, "UEL must be 0, 1, 2 or 3");
        checks.check(VOS_ == 1 || VOS_ == 2, "VOS must be 1 or 2");
        checks.check(Vimin_ <= Vimax_, "Vimin must be less than or equal to Vimax");
        checks.check(Tc_ >= ZERO<RealT> && Tc1_ >= ZERO<RealT>, "Tc and Tc1 must be non-negative");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vamin_ <= Vamax_, "Vamin must be less than or equal to Vamax");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Kc_ >= ZERO<RealT> && Kf_ >= ZERO<RealT> && Klr_ >= ZERO<RealT>, "Kc, Kf and Klr must be non-negative");
        return checks;
      }

      /**
       * @brief Initialize Esst1a from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] efd Field voltage on the exciter base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Esst1a<real_type>::initialize(RealT* y, const RealT* w, RealT efd) const
      {
        const RealT ve = Math::clamp(w[VREF] - w[EC] + vs_on_ * w[VS] + uel_on_ * w[VUEL], Vimin_, Vimax_);
        const RealT vi = ve + uel_in_on_ * Math::ramp(w[VUEL] - ve);
        const RealT va = Ka_ * vi;

        // The gain multiplies the rounding of the references
        const RealT limit_tolerance = FOUR<RealT> * Ka_ * std::numeric_limits<RealT>::epsilon();
        if (va < Vamin_ - limit_tolerance || va > Vamax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Esst1a: initial regulator output is outside [Vamin, Vamax]. "
                                        "Check initial field voltage and limits\n";
          return -1;
        }

        const RealT vr = va + vs_out_on_ * w[VS] - Klr_ * Math::ramp(w[IFD] - Ilr_);
        const RealT vg = Math::min(vr + uel_out_on_ * Math::ramp(w[VUEL] - vr), w[VOEL]);

        y[VC]   = w[EC];
        y[XLL]  = vi;
        y[XLL1] = vi;
        y[VA]   = va;
        y[XF]   = vg;
        y[VI]   = vi;
        y[VLL]  = vi;
        y[VG]   = vg;
        y[EFD]  = efd;

        return 0;
      }

      /**
       * @brief Evaluate the Esst1a equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Esst1a<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type vc   = y[VC];
        const value_type xll  = y[XLL];
        const value_type xll1 = y[XLL1];
        const value_type va   = y[VA];
        const value_type xf   = y[XF];
        const value_type vi   = y[VI];
        const value_type vll  = y[VLL];
        const value_type vg   = y[VG];
        const value_type ec   = w[EC];
        const value_type ifd  = w[IFD];
        const value_type vref = w[VREF];
        const value_type vs   = w[VS];
        const value_type vuel = w[VUEL];
        const value_type voel = w[VOEL];

        const value_type vf = Kf_ / Tf_ * (vg - xf);
        const value_type ve = Math::clamp(vref - vc - vf + vs_on_ * vs + uel_on_ * vuel, Vimin_, Vimax_);
        const value_type vr = va + vs_out_on_ * vs - Klr_ * Math::ramp(ifd - Ilr_);

        f[VC]   = -yp[VC] + (ec - vc) / Tr_;
        f[XLL]  = -yp[XLL] + (vi - xll) / Tb_;
        f[XLL1] = -yp[XLL1] + (vll - xll1) / Tb1_;
        f[VA]   = -yp[VA] + Math::antiwindup(va, Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va, Vamin_, Vamax_) / Ta_;
        f[XF]   = -yp[XF] + (vg - xf) / Tf_;
        f[VI]   = -vi + ve + uel_in_on_ * Math::ramp(vuel - ve);
        f[VLL]  = -vll + Math::leadlag(vi, xll, Tc_, Tb_);
        f[VG]   = -vg + Math::min(vr + uel_out_on_ * Math::ramp(vuel - vr), voel);
        f[EFD]  = -y[EFD] + Math::max(ec * Vrmin_, Math::min(vg, ec * Vrmax_ - Kc_ * ifd));

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

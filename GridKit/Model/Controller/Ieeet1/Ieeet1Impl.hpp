/**
 * @file Ieeet1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 * @brief Definition of the IEEET1 exciter model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/IEEET1`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Ieeet1/Ieeet1.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Ieeet1<real_type>::Ieeet1(const data_type& data)
      {
        using ParameterT = Ieeet1Parameters;

        const ParameterReader reader(data, "Ieeet1");

        Tr_      = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Ka_      = reader.readReal(ParameterT::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Ke_      = reader.readReal(ParameterT::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(ParameterT::Te).value_or(Te_);
        Kf_      = reader.readReal(ParameterT::Kf).value_or(Kf_);
        Tf_      = reader.readNonNegative(ParameterT::Tf).value_or(Tf_);
        Vrmin_   = reader.readReal(ParameterT::Vrmin).value_or(Vrmin_);
        Vrmax_   = reader.readReal(ParameterT::Vrmax).value_or(Vrmax_);
        E1_      = reader.readReal(ParameterT::E1).value_or(E1_);
        E2_      = reader.readReal(ParameterT::E2).value_or(E2_);
        Se1_     = reader.readReal(ParameterT::Se1).value_or(Se1_);
        Se2_     = reader.readReal(ParameterT::Se2).value_or(Se2_);
        Ispdlim_ = reader.readReal(ParameterT::Ispdlim).value_or(Ispdlim_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Ieeet1<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT> || Te_ < TIME_CONSTANT_MINIMUM<RealT> || Tf_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Ieeet1: Tr, Ta, Te and Tf below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM<RealT>);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM<RealT>);

        // Points of the scaled-quadratic saturation. Without coefficients there is none
        SA_ = ZERO<RealT>;
        SB_ = ZERO<RealT>;
        if (Se1_ == ZERO<RealT> && Se2_ != ZERO<RealT>)
        {
          SA_ = E1_;
          SB_ = Se2_ * E2_ / ((E2_ - SA_) * (E2_ - SA_));
        }
        else if (Se1_ != ZERO<RealT> && Se2_ == ZERO<RealT>)
        {
          SA_ = E2_;
          SB_ = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }
        else if (Se1_ != ZERO<RealT>)
        {
          const RealT ratio = std::sqrt(Se2_ * E2_ / (Se1_ * E1_));

          SA_ = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_ = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

        Ke_eff_ = Ke_;
      }

      template <typename real_type>
      ConfigurationChecks Ieeet1<real_type>::verify() const
      {
        ConfigurationChecks checks("Ieeet1");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Ispdlim_ == ZERO<RealT> || Ispdlim_ == ONE<RealT>, "Ispdlim must be 0 or 1");
        if (Se1_ != ZERO<RealT> || Se2_ != ZERO<RealT>)
        {
          checks.check(E1_ > ZERO<RealT> && E2_ > ZERO<RealT>, "E1 and E2 must be positive when saturation is enabled");
          checks.check(Se1_ >= ZERO<RealT> && Se2_ >= ZERO<RealT>, "Se1 and Se2 must be non-negative when saturation is enabled");
          checks.check((E1_ < E2_ && Se1_ < Se2_) || (E2_ < E1_ && Se2_ < Se1_), "E1/E2 and Se1/Se2 must be ordered consistently");
        }
        return checks;
      }

      /**
       * @brief Initialize Ieeet1 from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] efd Field voltage on the exciter base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Ieeet1<real_type>::initialize(RealT* y, const RealT* w, RealT efd)
      {
        if (Ke_ == ZERO<RealT> && efd <= ZERO<RealT>)
        {
          Utilities::Logger::error() << "Ieeet1: automatic Ke requires positive initial field voltage.\n";
          return -1;
        }

        const RealT speed = ONE<RealT> + Ispdlim_ * w[OMEGA];
        if (speed == ZERO<RealT>)
        {
          Utilities::Logger::error() << "Ieeet1: zero shaft speed with speed dependence enabled.\n";
          return -1;
        }
        const RealT efdp = efd / speed;
        const RealT ksat = SB_ * Math::qramp(efdp - SA_);
        // Automatic excitation puts the regulator at one tenth of its upper limit.
        if (Ke_ == ZERO<RealT>)
        {
          Ke_eff_ = (Vrmax_ / static_cast<RealT>(10.0) - ksat) / efdp;
        }

        const RealT vr              = Ke_eff_ * efdp + ksat;
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (vr < Vrmin_ - limit_tolerance || vr > Vrmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Ieeet1: initial regulator output is outside [Vrmin, Vrmax]. "
                                        "Check initial field voltage and limits\n";
          return -1;
        }

        y[VTS]  = w[EC];
        y[VR]   = vr;
        y[EFDP] = efdp;
        y[VFX]  = Kf_ / Tf_ * efdp;
        y[VTR]  = w[VREF] + w[VS] + w[VUEL] + w[VOEL] - w[EC];
        y[VF]   = ZERO<RealT>;
        y[VE]   = ksat;
        y[KSAT] = ksat;
        y[EFD]  = efd;

        return 0;
      }

      /**
       * @brief Evaluate the Ieeet1 equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Ieeet1<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type vts   = y[VTS];
        const value_type vr    = y[VR];
        const value_type efdp  = y[EFDP];
        const value_type vfx   = y[VFX];
        const value_type vtr   = y[VTR];
        const value_type vf    = y[VF];
        const value_type ve    = y[VE];
        const value_type ksat  = y[KSAT];
        const value_type ec    = w[EC];
        const value_type omega = w[OMEGA];
        const value_type vref  = w[VREF];
        const value_type vs    = w[VS];
        const value_type vuel  = w[VUEL];
        const value_type voel  = w[VOEL];

        f[VTS]  = -yp[VTS] + (ec - vts) / Tr_;
        f[VR]   = -yp[VR] + Math::antiwindup(vr, (-vr + Ka_ * vtr) / Ta_, Vrmin_, Vrmax_);
        f[EFDP] = -yp[EFDP] + (vr - ve - Ke_eff_ * efdp) / Te_;
        f[VFX]  = -yp[VFX] + vf / Tf_;
        f[VTR]  = -vtr - vts + vref + vs + vuel + voel - vf;
        f[VF]   = -vf - vfx + Kf_ / Tf_ * efdp;
        f[VE]   = -ve + ksat;
        f[KSAT] = -ksat + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -y[EFD] + (ONE<RealT> + Ispdlim_ * omega) * efdp;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

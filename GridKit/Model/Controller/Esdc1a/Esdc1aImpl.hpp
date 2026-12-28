/**
 * @file Esdc1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC1A exciter model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESDC1A`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Esdc1a/Esdc1a.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Esdc1a<real_type>::Esdc1a(const data_type& data)
      {
        using ParameterT = Esdc1aParameters;

        const ParameterReader reader(data, "Esdc1a");

        Tr_     = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Ka_     = reader.readReal(ParameterT::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(ParameterT::Tb).value_or(Tb_);
        Tc_     = reader.readReal(ParameterT::Tc).value_or(Tc_);
        Vrmax_  = reader.readReal(ParameterT::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(ParameterT::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(ParameterT::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(ParameterT::Te).value_or(Te_);
        Kf_     = reader.readReal(ParameterT::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(ParameterT::Tf1).value_or(Tf1_);
        Spdmlt_ = reader.readBool(ParameterT::Spdmlt).value_or(Spdmlt_);
        E1_     = reader.readReal(ParameterT::E1).value_or(E1_);
        Se1_    = reader.readReal(ParameterT::Se1).value_or(Se1_);
        E2_     = reader.readReal(ParameterT::E2).value_or(E2_);
        Se2_    = reader.readReal(ParameterT::Se2).value_or(Se2_);
        UEL_    = reader.readInteger(ParameterT::UEL).value_or(UEL_);
        exclim_ = reader.readBool(ParameterT::exclim).value_or(exclim_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Esdc1a<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT> || Tb_ < TIME_CONSTANT_MINIMUM<RealT> || Te_ < TIME_CONSTANT_MINIMUM<RealT> || Tf1_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Esdc1a: Tr, Ta, Tb, Te and Tf1 below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM<RealT>);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM<RealT>);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM<RealT>);

        spd_on_ = ZERO<RealT>;
        uel_on_ = ZERO<RealT>;
        lim_on_ = ZERO<RealT>;
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
        if (UEL_ >= 2)
        {
          uel_on_ = ONE<RealT>;
        }
        if (exclim_)
        {
          lim_on_ = ONE<RealT>;
        }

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
      ConfigurationChecks Esdc1a<real_type>::verify() const
      {
        ConfigurationChecks checks("Esdc1a");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL_ <= 3, "UEL must be 0, 1, 2 or 3");
        if (Se1_ != ZERO<RealT> || Se2_ != ZERO<RealT>)
        {
          checks.check(E1_ > ZERO<RealT> && E2_ > ZERO<RealT>, "E1 and E2 must be positive when saturation is enabled");
          checks.check(Se1_ >= ZERO<RealT> && Se2_ >= ZERO<RealT>, "Se1 and Se2 must be non-negative when saturation is enabled");
          checks.check((E1_ < E2_ && Se1_ < Se2_) || (E2_ < E1_ && Se2_ < Se1_), "E1/E2 and Se1/Se2 must be ordered consistently");
        }
        return checks;
      }

      /**
       * @brief Initialize Esdc1a from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] efd Field voltage on the exciter base.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Esdc1a<real_type>::initialize(RealT* y, const RealT* w, RealT efd)
      {
        if (Ke_ == ZERO<RealT> && efd <= ZERO<RealT>)
        {
          Utilities::Logger::error() << "Esdc1a: automatic Ke requires positive initial field voltage.\n";
          return -1;
        }

        const RealT speed = ONE<RealT> + spd_on_ * w[OMEGA];
        if (speed == ZERO<RealT>)
        {
          Utilities::Logger::error() << "Esdc1a: zero shaft speed with speed dependence enabled.\n";
          return -1;
        }
        const RealT efdp = efd / speed;
        const RealT se   = SB_ * Math::qramp(efdp - SA_);
        // Automatic excitation puts the regulator at one tenth of its upper limit.
        if (Ke_ == ZERO<RealT>)
        {
          Ke_eff_ = (Vrmax_ / static_cast<RealT>(10.0) - se) / efdp;
        }

        const RealT vfe             = Ke_eff_ * efdp + se;
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (vfe < Vrmin_ - limit_tolerance || vfe > Vrmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Esdc1a: initial regulator output is outside [Vrmin, Vrmax]. "
                                        "Check initial field voltage and limits\n";
          return -1;
        }
        if (lim_on_ * efdp < ZERO<RealT>)
        {
          Utilities::Logger::error() << "Esdc1a: initial field voltage is below its lower limit of zero. "
                                        "Check initial field voltage and limits\n";
          return -1;
        }

        const RealT ev = w[VREF] + w[VS] + uel_on_ * w[VUEL] - w[EC];

        y[EFDP] = efdp;
        y[VC]   = w[EC];
        y[VR]   = vfe;
        y[VF]   = ZERO<RealT>;
        y[XLL]  = ev;
        y[EV]   = ev;
        y[VLL]  = ev;
        y[VHV]  = uel_on_ * ev + (ONE<RealT> - uel_on_) * Math::max(ev, w[VUEL]);
        y[SE]   = se;
        y[VFE]  = vfe;
        y[EFD]  = efd;

        return 0;
      }

      /**
       * @brief Evaluate the Esdc1a equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Esdc1a<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
      {
        const value_type efdp  = y[EFDP];
        const value_type vc    = y[VC];
        const value_type vr    = y[VR];
        const value_type vf    = y[VF];
        const value_type xll   = y[XLL];
        const value_type ev    = y[EV];
        const value_type vll   = y[VLL];
        const value_type vhv   = y[VHV];
        const value_type se    = y[SE];
        const value_type vfe   = y[VFE];
        const value_type ec    = w[EC];
        const value_type omega = w[OMEGA];
        const value_type vref  = w[VREF];
        const value_type vs    = w[VS];
        const value_type vuel  = w[VUEL];

        const value_type above    = Math::above(efdp, ZERO<RealT>);
        const value_type rate     = (vr - vfe) / Te_;
        const value_type limited  = above * rate + (ONE<RealT> - above) * Math::sigmoid(rate) * rate;
        const value_type efdp_dot = (ONE<RealT> - lim_on_) * rate + lim_on_ * limited;

        f[EFDP] = -yp[EFDP] + efdp_dot;
        f[VC]   = -yp[VC] + (ec - vc) / Tr_;
        f[VR]   = -yp[VR] + Math::antiwindup(vr, -vr + Ka_ * vhv, Vrmin_, Vrmax_) / Ta_;
        f[VF]   = -yp[VF] + (-vf + Kf_ * efdp_dot) / Tf1_;
        f[XLL]  = -yp[XLL] + (ev - xll) / Tb_;
        f[EV]   = -ev + vref + vs + uel_on_ * vuel - vc - vf;
        f[VLL]  = -vll + Math::leadlag(ev, xll, Tc_, Tb_);
        f[VHV]  = -vhv + uel_on_ * vll + (ONE<RealT> - uel_on_) * Math::max(vll, vuel);
        f[SE]   = -se + SB_ * Math::qramp(efdp - SA_);
        f[VFE]  = -vfe + Ke_eff_ * efdp + se;
        f[EFD]  = -y[EFD] + (ONE<RealT> + spd_on_ * omega) * efdp;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

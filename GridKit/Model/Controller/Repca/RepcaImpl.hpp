/**
 * @file RepcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCA plant controller model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REPCA`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Model/Controller/Repca/Repca.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Repca<real_type>::Repca(const data_type& data)
      {
        using ParameterT = RepcaParameters;

        const ParameterReader reader(data, "Repca");

        mva_       = reader.readReal(ParameterT::mva).value_or(mva_);
        VcompFlag_ = reader.readBool(ParameterT::VcompFlag).value_or(VcompFlag_);
        RefFlag_   = reader.readBool(ParameterT::RefFlag).value_or(RefFlag_);
        Freqflag_  = reader.readBool(ParameterT::Freqflag).value_or(Freqflag_);
        Tfltr_     = reader.readNonNegative(ParameterT::Tfltr).value_or(Tfltr_);
        Vfrz_      = reader.readReal(ParameterT::Vfrz).value_or(Vfrz_);
        Rc_        = reader.readReal(ParameterT::Rc).value_or(Rc_);
        Xc_        = reader.readReal(ParameterT::Xc).value_or(Xc_);
        Kc_        = reader.readReal(ParameterT::Kc).value_or(Kc_);
        dbdlow_    = reader.readReal(ParameterT::dbdlow).value_or(dbdlow_);
        dbdupper_  = reader.readReal(ParameterT::dbdupper).value_or(dbdupper_);
        emax_      = reader.readReal(ParameterT::emax).value_or(emax_);
        emin_      = reader.readReal(ParameterT::emin).value_or(emin_);
        Kp_        = reader.readReal(ParameterT::Kp).value_or(Kp_);
        Ki_        = reader.readReal(ParameterT::Ki).value_or(Ki_);
        Qmax_      = reader.readReal(ParameterT::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(ParameterT::Qmin).value_or(Qmin_);
        Tft_       = reader.readNonNegative(ParameterT::Tft).value_or(Tft_);
        Tfv_       = reader.readNonNegative(ParameterT::Tfv).value_or(Tfv_);
        Tp_        = reader.readNonNegative(ParameterT::Tp).value_or(Tp_);
        fdbd1_     = reader.readReal(ParameterT::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readReal(ParameterT::fdbd2).value_or(fdbd2_);
        Ddn_       = reader.readReal(ParameterT::Ddn).value_or(Ddn_);
        Dup_       = reader.readReal(ParameterT::Dup).value_or(Dup_);
        femax_     = reader.readReal(ParameterT::femax).value_or(femax_);
        femin_     = reader.readReal(ParameterT::femin).value_or(femin_);
        Kpg_       = reader.readReal(ParameterT::Kpg).value_or(Kpg_);
        Kig_       = reader.readReal(ParameterT::Kig).value_or(Kig_);
        Pmax_      = reader.readReal(ParameterT::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(ParameterT::Pmin).value_or(Pmin_);
        Tlag_      = reader.readNonNegative(ParameterT::Tlag).value_or(Tlag_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Repca<real_type>::setDerivedParameters()
      {
        if (Tfltr_ < TIME_CONSTANT_MINIMUM<RealT> || Tfv_ < TIME_CONSTANT_MINIMUM<RealT> || Tp_ < TIME_CONSTANT_MINIMUM<RealT> || Tlag_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Repca: Tfltr, Tfv, Tp and Tlag below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tfltr_ = std::max(Tfltr_, TIME_CONSTANT_MINIMUM<RealT>);
        Tfv_   = std::max(Tfv_, TIME_CONSTANT_MINIMUM<RealT>);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM<RealT>);
        Tlag_  = std::max(Tlag_, TIME_CONSTANT_MINIMUM<RealT>);

        vcomp_on_  = static_cast<RealT>(VcompFlag_);
        vcomp_off_ = ONE<RealT> - vcomp_on_;
        ref_on_    = static_cast<RealT>(RefFlag_);
        ref_off_   = ONE<RealT> - ref_on_;
        freq_on_   = static_cast<RealT>(Freqflag_);

        q_feedback_gain_ = ZERO<RealT>;
        q_integral_gain_ = Ki_;
        if (Kp_ > ZERO<RealT>)
        {
          q_feedback_gain_ = Ki_ / Kp_;
          q_integral_gain_ = ZERO<RealT>;
        }

        p_feedback_gain_ = ZERO<RealT>;
        p_integral_gain_ = Kig_;
        if (Kpg_ > ZERO<RealT>)
        {
          p_feedback_gain_ = Kig_ / Kpg_;
          p_integral_gain_ = ZERO<RealT>;
        }
      }

      template <typename real_type>
      ConfigurationChecks Repca<real_type>::verify() const
      {
        ConfigurationChecks checks("Repca");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(dbdlow_ <= ZERO<RealT> && ZERO<RealT> <= dbdupper_, "dbdlow <= 0 <= dbdupper is required");
        checks.check(emin_ <= ZERO<RealT> && ZERO<RealT> <= emax_, "emin <= 0 <= emax is required");
        checks.check(Kp_ >= ZERO<RealT> && Kpg_ >= ZERO<RealT>, "Kp and Kpg must be non-negative");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(fdbd1_ <= ZERO<RealT> && ZERO<RealT> <= fdbd2_, "fdbd1 <= 0 <= fdbd2 is required");
        checks.check(Ddn_ >= ZERO<RealT> && Dup_ >= ZERO<RealT>, "Ddn and Dup must be non-negative");
        checks.check(femin_ <= ZERO<RealT> && ZERO<RealT> <= femax_, "femin <= 0 <= femax is required");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        return checks;
      }

      /// Magnitude of the voltage behind the line drop in the terminal-voltage frame.
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Repca<real_type>::compensatedVoltage(value_type v, value_type p, value_type q) const
      {
        const value_type vsafe = Math::max(v, V_MINIMUM);
        const value_type vr    = v - (Rc_ * p + Xc_ * q) / vsafe;
        const value_type vi    = (Rc_ * q - Xc_ * p) / vsafe;
        // Keep the derivative finite at zero voltage.
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /**
       * @brief Initialize Repca from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] qext Reactive-power reference on the system base.
       * @param[in] pext Active-power reference on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Repca<real_type>::initialize(RealT* y, const RealT* w, RealT qext, RealT pext, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const RealT p      = scale * w[P];
        const RealT q      = scale * w[Q];
        const RealT vldc   = compensatedVoltage(w[V], p, q);
        const RealT vdroop = w[V] + Kc_ * q;
        const RealT vctrl  = vcomp_on_ * vldc + vcomp_off_ * vdroop;

        const RealT erq    = ref_on_ * (w[VREF] - vctrl) + ref_off_ * (scale * w[QREF] - q);
        const RealT erqdb  = Math::deadband2(erq, dbdlow_, dbdupper_);
        const RealT erqlim = Math::clamp(erqdb, emin_, emax_);
        const RealT qpi    = scale * qext;

        const RealT ef    = Math::deadband2(w[FREQREF] - w[FREQ], fdbd1_, fdbd2_);
        const RealT ep    = freq_on_ * (scale * w[PREF] - p + ef * (Ddn_ + (Dup_ - Ddn_) * Math::sigmoid(ef)));
        const RealT eplim = Math::clamp(ep, femin_, femax_);
        const RealT ppi   = freq_on_ * scale * pext + (ONE<RealT> - freq_on_) * std::clamp(p, Pmin_, Pmax_);

        y[VMEAS]  = vctrl;
        y[QMEAS]  = q;
        y[XQPI]   = inverseClamp(qpi, Qmin_, Qmax_) - Kp_ * erqlim;
        y[XQLAG]  = qpi;
        y[PMEAS]  = p;
        y[XPPI]   = inverseClamp(ppi, Pmin_, Pmax_) - Kpg_ * eplim;
        y[XPLAG]  = ppi;
        y[VLDC]   = vldc;
        y[VDROOP] = vdroop;
        y[VCTRL]  = vctrl;
        y[SFRZ]   = Math::above(w[V], Vfrz_);
        y[ERQ]    = erq;
        y[ERQDB]  = erqdb;
        y[ERQLIM] = erqlim;
        y[QPI]    = qpi;
        y[QEXT]   = qext;
        y[EF]     = ef;
        y[EP]     = ep;
        y[EPLIM]  = eplim;
        y[PPI]    = ppi;
        y[PEXT]   = pext;

        return 0;
      }

      /**
       * @brief Evaluate the Repca equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @param[in] va_system_base System power base in VA.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Repca<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const value_type vmeas   = y[VMEAS];
        const value_type qmeas   = y[QMEAS];
        const value_type xqpi    = y[XQPI];
        const value_type xqlag   = y[XQLAG];
        const value_type pmeas   = y[PMEAS];
        const value_type xppi    = y[XPPI];
        const value_type xplag   = y[XPLAG];
        const value_type vldc    = y[VLDC];
        const value_type vdroop  = y[VDROOP];
        const value_type vctrl   = y[VCTRL];
        const value_type sfrz    = y[SFRZ];
        const value_type erq     = y[ERQ];
        const value_type erqdb   = y[ERQDB];
        const value_type erqlim  = y[ERQLIM];
        const value_type qpi     = y[QPI];
        const value_type qext    = scale * y[QEXT];
        const value_type ef      = y[EF];
        const value_type ep      = y[EP];
        const value_type eplim   = y[EPLIM];
        const value_type ppi     = y[PPI];
        const value_type pext    = scale * y[PEXT];
        const value_type v       = w[V];
        const value_type p       = scale * w[P];
        const value_type q       = scale * w[Q];
        const value_type freq    = w[FREQ];
        const value_type vref    = w[VREF];
        const value_type pref    = scale * w[PREF];
        const value_type qref    = scale * w[QREF];
        const value_type freqref = w[FREQREF];

        const value_type q_pi_rate = q_feedback_gain_ * (qpi - Math::clamp(xqpi, Qmin_, Qmax_)) + Math::antiwindup(xqpi, q_integral_gain_ * erqlim, Qmin_, Qmax_);
        const value_type p_pi_rate = p_feedback_gain_ * (ppi - Math::clamp(xppi, Pmin_, Pmax_)) + Math::antiwindup(xppi, p_integral_gain_ * eplim, Pmin_, Pmax_);

        f[VMEAS]  = -yp[VMEAS] + (vctrl - vmeas) / Tfltr_;
        f[QMEAS]  = -yp[QMEAS] + (q - qmeas) / Tfltr_;
        f[XQPI]   = -yp[XQPI] + sfrz * q_pi_rate;
        f[XQLAG]  = -yp[XQLAG] + (qpi - xqlag) / Tfv_;
        f[PMEAS]  = -yp[PMEAS] + (p - pmeas) / Tp_;
        f[XPPI]   = -yp[XPPI] + p_pi_rate;
        f[XPLAG]  = -yp[XPLAG] + (ppi - xplag) / Tlag_;
        f[VLDC]   = -vldc + compensatedVoltage(v, p, q);
        f[VDROOP] = -vdroop + v + Kc_ * q;
        f[VCTRL]  = -vctrl + vcomp_on_ * vldc + vcomp_off_ * vdroop;
        f[SFRZ]   = -sfrz + Math::above(v, Vfrz_);
        f[ERQ]    = -erq + ref_on_ * (vref - vmeas) + ref_off_ * (qref - qmeas);
        f[ERQDB]  = -erqdb + Math::deadband2(erq, dbdlow_, dbdupper_);
        f[ERQLIM] = -erqlim + Math::clamp(erqdb, emin_, emax_);
        f[QPI]    = -qpi + Math::clamp(Kp_ * erqlim + xqpi, Qmin_, Qmax_);
        f[QEXT]   = -qext + Math::leadlag(qpi, xqlag, Tft_, Tfv_);
        f[EF]     = -ef + Math::deadband2(freqref - freq, fdbd1_, fdbd2_);
        f[EP]     = -ep + freq_on_ * (pref - pmeas + ef * (Ddn_ + (Dup_ - Ddn_) * Math::sigmoid(ef)));
        f[EPLIM]  = -eplim + Math::clamp(ep, femin_, femax_);
        f[PPI]    = -ppi + Math::clamp(Kpg_ * eplim + xppi, Pmin_, Pmax_);
        f[PEXT]   = -pext + freq_on_ * xplag;

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

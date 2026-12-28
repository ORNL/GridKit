/**
 * @file ReecbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECB electrical controller model.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REECB`.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/CurrentLimits.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Model/Controller/Reecb/Reecb.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Reecb<real_type>::Reecb(const data_type& data)
      {
        using ParameterT = ReecbParameters;

        const ParameterReader reader(data, "Reecb");

        mva_    = reader.readReal(ParameterT::mva).value_or(mva_);
        PfFlag_ = reader.readBool(ParameterT::PfFlag).value_or(PfFlag_);
        VFlag_  = reader.readBool(ParameterT::VFlag).value_or(VFlag_);
        QFlag_  = reader.readBool(ParameterT::QFlag).value_or(QFlag_);
        Pqflag_ = reader.readBool(ParameterT::Pqflag).value_or(Pqflag_);
        Trv_    = reader.readNonNegative(ParameterT::Trv).value_or(Trv_);
        Tp_     = reader.readNonNegative(ParameterT::Tp).value_or(Tp_);
        Vdip_   = reader.readReal(ParameterT::Vdip).value_or(Vdip_);
        Vup_    = reader.readReal(ParameterT::Vup).value_or(Vup_);
        dbd1_   = reader.readReal(ParameterT::dbd1).value_or(dbd1_);
        dbd2_   = reader.readReal(ParameterT::dbd2).value_or(dbd2_);
        if (const auto vref = reader.readReal(ParameterT::Vref0))
        {
          Vref0_       = *vref;
          Vref0_given_ = true;
        }
        kqv_   = reader.readReal(ParameterT::kqv).value_or(kqv_);
        Iql1_  = reader.readReal(ParameterT::Iql1).value_or(Iql1_);
        Iqh1_  = reader.readReal(ParameterT::Iqh1).value_or(Iqh1_);
        Qmax_  = reader.readReal(ParameterT::Qmax).value_or(Qmax_);
        Qmin_  = reader.readReal(ParameterT::Qmin).value_or(Qmin_);
        Kqp_   = reader.readReal(ParameterT::Kqp).value_or(Kqp_);
        Kqi_   = reader.readReal(ParameterT::Kqi).value_or(Kqi_);
        Vmax_  = reader.readReal(ParameterT::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(ParameterT::Vmin).value_or(Vmin_);
        Kvp_   = reader.readReal(ParameterT::Kvp).value_or(Kvp_);
        Kvi_   = reader.readReal(ParameterT::Kvi).value_or(Kvi_);
        Tiq_   = reader.readNonNegative(ParameterT::Tiq).value_or(Tiq_);
        Tpord_ = reader.readNonNegative(ParameterT::Tpord).value_or(Tpord_);
        dPmax_ = reader.readReal(ParameterT::dPmax).value_or(dPmax_);
        dPmin_ = reader.readReal(ParameterT::dPmin).value_or(dPmin_);
        Pmax_  = reader.readReal(ParameterT::Pmax).value_or(Pmax_);
        Pmin_  = reader.readReal(ParameterT::Pmin).value_or(Pmin_);
        Imax_  = reader.readReal(ParameterT::Imax).value_or(Imax_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Reecb<real_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM<RealT> || Tp_ < TIME_CONSTANT_MINIMUM<RealT> || Tiq_ < TIME_CONSTANT_MINIMUM<RealT> || Tpord_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Reecb: Trv, Tp, Tiq and Tpord below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Trv_   = std::max(Trv_, TIME_CONSTANT_MINIMUM<RealT>);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM<RealT>);
        Tiq_   = std::max(Tiq_, TIME_CONSTANT_MINIMUM<RealT>);
        Tpord_ = std::max(Tpord_, TIME_CONSTANT_MINIMUM<RealT>);

        if (PfFlag_ && QFlag_)
        {
          Utilities::Logger::warning() << "Reecb: PfFlag and QFlag are both enabled; "
                                          "this is an atypical control configuration\n";
        }

        pf_on_    = static_cast<RealT>(PfFlag_);
        pf_off_   = ONE<RealT> - pf_on_;
        q_on_     = static_cast<RealT>(QFlag_);
        q_off_    = ONE<RealT> - q_on_;
        q_pi_on_  = static_cast<RealT>(QFlag_ && VFlag_);
        v_ref_on_ = static_cast<RealT>(QFlag_ && !VFlag_);
        q_ref_on_ = ONE<RealT> - v_ref_on_;
        pq_on_    = static_cast<RealT>(Pqflag_);
        pq_off_   = ONE<RealT> - pq_on_;
      }

      template <typename real_type>
      ConfigurationChecks Reecb<real_type>::verify() const
      {
        ConfigurationChecks checks("Reecb");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(!Vref0_given_ || Vref0_ > ZERO<RealT>, "Vref0 must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && ZERO<RealT> <= dbd2_, "dbd1 <= 0 <= dbd2 is required");
        checks.check(kqv_ >= ZERO<RealT>, "kqv must be non-negative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must be less than or equal to Iqh1");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(Kqp_ >= ZERO<RealT> && Kqi_ >= ZERO<RealT>, "Kqp and Kqi must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Kvp_ >= ZERO<RealT> && Kvi_ >= ZERO<RealT>, "Kvp and Kvi must be non-negative");
        checks.check(dPmin_ < ZERO<RealT> && ZERO<RealT> < dPmax_, "dPmin < 0 < dPmax is required");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        return checks;
      }

      /**
       * @brief Initialize Reecb from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] iqcmd Reactive-current order on the system base.
       * @param[in] ipcmd Active-current order on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Reecb<real_type>::initialize(RealT* y, const RealT* w, RealT iqcmd, RealT ipcmd, RealT va_system_base)
      {
        if (!Vref0_given_)
        {
          if (w[VT] <= ZERO<RealT>)
          {
            Utilities::Logger::error() << "Reecb: a positive initial terminal voltage is required without Vref0\n";
            return -1;
          }
          Vref0_ = w[VT];
        }

        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const RealT pord            = scale * w[PREF];
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (pord < Pmin_ - limit_tolerance || pord > Pmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Reecb: initial active-power order is outside [Pmin, Pmax]. "
                                        "Check initial dispatch and limits\n";
          return -1;
        }

        const RealT pmeas = scale * w[PE];
        const RealT vsafe = Math::max(w[VT], V_MINIMUM);
        const RealT iqv   = Math::clamp(kqv_ * Math::deadband2(Vref0_ - w[VT], dbd1_, dbd2_), Iql1_, Iqh1_);
        const RealT qref  = q_ref_on_ * (pf_on_ * pmeas * std::tan(w[PFAREF]) + pf_off_ * scale * w[QEXT]);
        const RealT eq    = Math::clamp(qref, Qmin_, Qmax_) - scale * w[QGEN];

        y[VMEAS] = w[VT];
        y[PMEAS] = pmeas;
        y[QV]    = q_off_ * qref / vsafe;
        y[PORD]  = pord;
        y[VSAFE] = vsafe;
        y[SDIP]  = Math::inside(w[VT], Vdip_, Vup_);
        y[IQV]   = iqv;
        y[QREF]  = qref;
        y[EQ]    = eq;
        y[IQCMD] = iqcmd;
        y[IPCMD] = ipcmd;

        y[RPORD]         = ZERO<RealT>;
        const RealT high = scale * (pq_on_ * ipcmd + pq_off_ * iqcmd);
        y[ILCAP]         = currentCapacity(Imax_, high);
        y[IQMAX]         = pq_on_ * y[ILCAP] + pq_off_ * Imax_;
        y[IPMAX]         = pq_on_ * Imax_ + pq_off_ * y[ILCAP];

        const RealT iqmax = nonnegativeLimit(y[IQMAX]);
        const RealT xpiq  = q_pi_on_ * (inverseClamp(w[VT], Vmin_, Vmax_) - Kqp_ * eq);
        const RealT vpiq  = Math::clamp(Kqp_ * eq + xpiq, Vmin_, Vmax_);
        const RealT epiv  = q_pi_on_ * vpiq + v_ref_on_ * Math::clamp(w[QEXT], Vmin_, Vmax_) - q_on_ * w[VT];
        const RealT iqraw = inverseClamp(scale * iqcmd, -iqmax, iqmax);
        const RealT xpiv  = q_on_ * (inverseClamp(iqraw - iqv, -iqmax, iqmax) - Kvp_ * epiv);

        y[XPIQ]   = xpiq;
        y[XPIV]   = xpiv;
        y[VPIQ]   = vpiq;
        y[EPIV]   = epiv;
        y[IQBASE] = Math::clamp(Kvp_ * epiv + xpiv, -iqmax, iqmax);
        y[IQRAW]  = q_on_ * y[IQBASE] + q_off_ * y[QV] + iqv;

        return 0;
      }

      /**
       * @brief Evaluate the Reecb equations.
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
      [[gnu::always_inline]] inline int Reecb<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const value_type vmeas  = y[VMEAS];
        const value_type pmeas  = y[PMEAS];
        const value_type xpiq   = y[XPIQ];
        const value_type xpiv   = y[XPIV];
        const value_type qv     = y[QV];
        const value_type pord   = y[PORD];
        const value_type vsafe  = y[VSAFE];
        const value_type sdip   = y[SDIP];
        const value_type iqv    = y[IQV];
        const value_type qref   = y[QREF];
        const value_type eq     = y[EQ];
        const value_type vpiq   = y[VPIQ];
        const value_type epiv   = y[EPIV];
        const value_type rpord  = y[RPORD];
        const value_type ilcap  = y[ILCAP];
        const value_type iqmax  = y[IQMAX];
        const value_type ipmax  = y[IPMAX];
        const value_type iqbase = y[IQBASE];
        const value_type iqraw  = y[IQRAW];
        const value_type iqcmd  = scale * y[IQCMD];
        const value_type ipcmd  = scale * y[IPCMD];
        const value_type vt     = w[VT];
        const value_type pe     = scale * w[PE];
        const value_type qgen   = scale * w[QGEN];
        const value_type qext   = w[QEXT];
        const value_type pfaref = w[PFAREF];
        const value_type pref   = scale * w[PREF];

        const value_type verr  = Math::deadband2(Vref0_ - vmeas, dbd1_, dbd2_);
        const value_type q_pi  = Kqp_ * eq + xpiq;
        const value_type v_pi  = Kvp_ * epiv + xpiv;
        const value_type fpord = (pref - pord) / Tpord_;

        const value_type high     = pq_on_ * ipcmd + pq_off_ * iqcmd;
        const value_type iq_limit = nonnegativeLimit(iqmax);
        const value_type ip_limit = nonnegativeLimit(ipmax);

        f[VMEAS]  = -yp[VMEAS] + (vt - vmeas) / Trv_;
        f[PMEAS]  = -yp[PMEAS] + (pe - pmeas) / Tp_;
        f[XPIQ]   = -yp[XPIQ] + q_pi_on_ * sdip * Math::antiwindup(q_pi, Kqi_ * eq, Vmin_, Vmax_);
        f[XPIV]   = -yp[XPIV] + q_on_ * sdip * Math::antiwindup(v_pi, Kvi_ * epiv, -iq_limit, iq_limit);
        f[QV]     = -yp[QV] + q_off_ * sdip * (qref / vsafe - qv) / Tiq_;
        f[PORD]   = -yp[PORD] + sdip * Math::antiwindup(pord, rpord, Pmin_, Pmax_);
        f[VSAFE]  = -vsafe + Math::max(vmeas, V_MINIMUM);
        f[SDIP]   = -sdip + Math::inside(vt, Vdip_, Vup_);
        f[IQV]    = -iqv + Math::clamp(kqv_ * verr, Iql1_, Iqh1_);
        f[QREF]   = -qref + q_ref_on_ * (pf_on_ * pmeas * std::tan(pfaref) + pf_off_ * scale * qext);
        f[EQ]     = -eq + Math::clamp(qref, Qmin_, Qmax_) - qgen;
        f[VPIQ]   = -vpiq + Math::clamp(q_pi, Vmin_, Vmax_);
        f[EPIV]   = -epiv + q_pi_on_ * vpiq + v_ref_on_ * Math::clamp(qext, Vmin_, Vmax_) - q_on_ * vmeas;
        f[RPORD]  = -rpord + fpord / (ONE<RealT> + Math::ramp(fpord / dPmax_ - ONE<RealT>) + Math::ramp(fpord / dPmin_ - ONE<RealT>));
        f[ILCAP]  = -ilcap + currentCapacity(Imax_, high);
        f[IQMAX]  = -iqmax + pq_on_ * ilcap + pq_off_ * Imax_;
        f[IPMAX]  = -ipmax + pq_on_ * Imax_ + pq_off_ * ilcap;
        f[IQBASE] = -iqbase + Math::clamp(v_pi, -iq_limit, iq_limit);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + q_off_ * qv + iqv;
        f[IQCMD]  = -iqcmd + Math::clamp(iqraw, -iq_limit, iq_limit);
        f[IPCMD]  = -ipcmd + Math::clamp(pord / vsafe, ZERO<RealT>, ip_limit);

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

/**
 * @file ReecaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REECA electrical controller model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/CurrentLimits.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Model/Controller/Reeca/Reeca.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Reeca<real_type>::Reeca(const data_type& data)
      {
        using ParameterT = ReecaParameters;

        const ParameterReader reader(data, "Reeca");

        mva_    = reader.readReal(ParameterT::mva).value_or(mva_);
        PfFlag_ = reader.readBool(ParameterT::PfFlag).value_or(PfFlag_);
        VFlag_  = reader.readBool(ParameterT::VFlag).value_or(VFlag_);
        QFlag_  = reader.readBool(ParameterT::QFlag).value_or(QFlag_);
        Pflag_  = reader.readBool(ParameterT::Pflag).value_or(Pflag_);
        Pqflag_ = reader.readBool(ParameterT::Pqflag).value_or(Pqflag_);
        Trv_    = reader.readNonNegative(ParameterT::Trv).value_or(Trv_);
        Tp_     = reader.readNonNegative(ParameterT::Tp).value_or(Tp_);
        Vref1_  = reader.readReal(ParameterT::Vref1).value_or(Vref1_);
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
        Iqfrz_ = reader.readReal(ParameterT::Iqfrz).value_or(Iqfrz_);
        Thld_  = reader.readReal(ParameterT::Thld).value_or(Thld_);
        Thld2_ = reader.readReal(ParameterT::Thld2).value_or(Thld2_);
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
        Vq1_   = reader.readReal(ParameterT::Vq1).value_or(Vq1_);
        Iq1_   = reader.readReal(ParameterT::Iq1).value_or(Iq1_);
        Vq2_   = reader.readReal(ParameterT::Vq2).value_or(Vq2_);
        Iq2_   = reader.readReal(ParameterT::Iq2).value_or(Iq2_);
        Vq3_   = reader.readReal(ParameterT::Vq3).value_or(Vq3_);
        Iq3_   = reader.readReal(ParameterT::Iq3).value_or(Iq3_);
        Vq4_   = reader.readReal(ParameterT::Vq4).value_or(Vq4_);
        Iq4_   = reader.readReal(ParameterT::Iq4).value_or(Iq4_);
        Vp1_   = reader.readReal(ParameterT::Vp1).value_or(Vp1_);
        Ip1_   = reader.readReal(ParameterT::Ip1).value_or(Ip1_);
        Vp2_   = reader.readReal(ParameterT::Vp2).value_or(Vp2_);
        Ip2_   = reader.readReal(ParameterT::Ip2).value_or(Ip2_);
        Vp3_   = reader.readReal(ParameterT::Vp3).value_or(Vp3_);
        Ip3_   = reader.readReal(ParameterT::Ip3).value_or(Ip3_);
        Vp4_   = reader.readReal(ParameterT::Vp4).value_or(Vp4_);
        Ip4_   = reader.readReal(ParameterT::Ip4).value_or(Ip4_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Reeca<real_type>::setDerivedParameters()
      {
        if (Trv_ < TIME_CONSTANT_MINIMUM<RealT> || Tp_ < TIME_CONSTANT_MINIMUM<RealT> || Tiq_ < TIME_CONSTANT_MINIMUM<RealT> || Tpord_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Reeca: Trv, Tp, Tiq and Tpord below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Trv_   = std::max(Trv_, TIME_CONSTANT_MINIMUM<RealT>);
        Tp_    = std::max(Tp_, TIME_CONSTANT_MINIMUM<RealT>);
        Tiq_   = std::max(Tiq_, TIME_CONSTANT_MINIMUM<RealT>);
        Tpord_ = std::max(Tpord_, TIME_CONSTANT_MINIMUM<RealT>);

        if (PfFlag_ && QFlag_)
        {
          Utilities::Logger::warning() << "Reeca: PfFlag and QFlag are both enabled; "
                                          "this is an atypical control configuration\n";
        }

        pf_on_      = static_cast<RealT>(PfFlag_);
        pf_off_     = ONE<RealT> - pf_on_;
        q_on_       = static_cast<RealT>(QFlag_);
        q_off_      = ONE<RealT> - q_on_;
        q_pi_on_    = static_cast<RealT>(QFlag_ && VFlag_);
        v_ref_on_   = static_cast<RealT>(QFlag_ && !VFlag_);
        q_ref_on_   = ONE<RealT> - v_ref_on_;
        pq_on_      = static_cast<RealT>(Pqflag_);
        pq_off_     = ONE<RealT> - pq_on_;
        p_speed_on_ = static_cast<RealT>(Pflag_);

        // All points at zero mean that no limit is given. The voltages then only keep the segments finite
        const auto nonzero = [](RealT value)
        { return value != ZERO<RealT>; };
        vdl1_on_  = static_cast<RealT>(std::ranges::any_of(std::array{Vq1_, Iq1_, Vq2_, Iq2_, Vq3_, Iq3_, Vq4_, Iq4_}, nonzero));
        vdl1_off_ = ONE<RealT> - vdl1_on_;
        vdl2_on_  = static_cast<RealT>(std::ranges::any_of(std::array{Vp1_, Ip1_, Vp2_, Ip2_, Vp3_, Ip3_, Vp4_, Ip4_}, nonzero));
        vdl2_off_ = ONE<RealT> - vdl2_on_;
        if (vdl1_on_ == ZERO<RealT>)
        {
          Vq2_ = ONE<RealT>;
          Vq3_ = TWO<RealT>;
          Vq4_ = THREE<RealT>;
        }
        if (vdl2_on_ == ZERO<RealT>)
        {
          Vp2_ = ONE<RealT>;
          Vp3_ = TWO<RealT>;
          Vp4_ = THREE<RealT>;
        }
      }

      template <typename real_type>
      ConfigurationChecks Reeca<real_type>::verify() const
      {
        ConfigurationChecks checks("Reeca");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(!Vref0_given_ || Vref0_ > ZERO<RealT>, "Vref0 must be positive");
        checks.check(Vdip_ < Vup_, "Vdip must be less than Vup");
        checks.check(dbd1_ <= ZERO<RealT> && ZERO<RealT> <= dbd2_, "dbd1 <= 0 <= dbd2 is required");
        checks.check(kqv_ >= ZERO<RealT>, "kqv must be non-negative");
        checks.check(Iql1_ <= Iqh1_, "Iql1 must be less than or equal to Iqh1");
        checks.check(Thld_ == ZERO<RealT> && Thld2_ == ZERO<RealT>, "Thld and Thld2 must be zero, since the delays after a voltage dip are not supported");
        checks.check(Qmin_ <= Qmax_, "Qmin must be less than or equal to Qmax");
        checks.check(Kqp_ >= ZERO<RealT> && Kqi_ >= ZERO<RealT>, "Kqp and Kqi must be non-negative");
        checks.check(Vmin_ <= Vmax_, "Vmin must be less than or equal to Vmax");
        checks.check(Kvp_ >= ZERO<RealT> && Kvi_ >= ZERO<RealT>, "Kvp and Kvi must be non-negative");
        checks.check(dPmin_ < ZERO<RealT> && ZERO<RealT> < dPmax_, "dPmin < 0 < dPmax is required");
        checks.check(Pmin_ <= Pmax_, "Pmin must be less than or equal to Pmax");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vq1_ < Vq2_ && Vq2_ < Vq3_ && Vq3_ < Vq4_, "Vq1 to Vq4 must be strictly increasing");
        checks.check(Iq1_ >= ZERO<RealT> && Iq2_ >= ZERO<RealT> && Iq3_ >= ZERO<RealT> && Iq4_ >= ZERO<RealT>, "Iq1 to Iq4 must be non-negative");
        checks.check(Vp1_ < Vp2_ && Vp2_ < Vp3_ && Vp3_ < Vp4_, "Vp1 to Vp4 must be strictly increasing");
        checks.check(Ip1_ >= ZERO<RealT> && Ip2_ >= ZERO<RealT> && Ip3_ >= ZERO<RealT> && Ip4_ >= ZERO<RealT>, "Ip1 to Ip4 must be non-negative");
        return checks;
      }

      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Reeca<real_type>::reactiveLimit(value_type voltage, value_type capacity) const
      {
        const value_type circle = pq_on_ * capacity + pq_off_ * Imax_;
        const value_type vdl    = Iq1_
                               + Math::linseg(voltage, Vq1_, Vq2_, Iq2_ - Iq1_)
                               + Math::linseg(voltage, Vq2_, Vq3_, Iq3_ - Iq2_)
                               + Math::linseg(voltage, Vq3_, Vq4_, Iq4_ - Iq3_);
        return vdl1_on_ * Math::min(vdl, circle) + vdl1_off_ * circle;
      }

      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Reeca<real_type>::activeLimit(value_type voltage, value_type capacity) const
      {
        const value_type circle = pq_off_ * capacity + pq_on_ * Imax_;
        const value_type vdl    = Ip1_
                               + Math::linseg(voltage, Vp1_, Vp2_, Ip2_ - Ip1_)
                               + Math::linseg(voltage, Vp2_, Vp3_, Ip3_ - Ip2_)
                               + Math::linseg(voltage, Vp3_, Vp4_, Ip4_ - Ip3_);
        return vdl2_on_ * Math::min(vdl, circle) + vdl2_off_ * circle;
      }

      /**
       * @brief Initialize Reeca from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] iqcmd Reactive-current order on the system base.
       * @param[in] ipcmd Active-current order on the system base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Reeca<real_type>::initialize(RealT* y, const RealT* w, RealT iqcmd, RealT ipcmd, RealT va_system_base)
      {
        if (!Vref0_given_)
        {
          if (w[VT] <= ZERO<RealT>)
          {
            Utilities::Logger::error() << "Reeca: a positive initial terminal voltage is required without Vref0\n";
            return -1;
          }
          Vref0_ = w[VT];
        }

        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const RealT pord            = (ONE<RealT> + p_speed_on_ * w[OMEGA]) * scale * w[PREF];
        const RealT limit_tolerance = FOUR<RealT> * std::numeric_limits<RealT>::epsilon();
        if (pord < Pmin_ - limit_tolerance || pord > Pmax_ + limit_tolerance)
        {
          Utilities::Logger::error() << "Reeca: initial active-power order is outside [Pmin, Pmax]. "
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
        y[IQMAX]         = reactiveLimit(w[VT], y[ILCAP]);
        y[IPMAX]         = activeLimit(w[VT], y[ILCAP]);

        const RealT iqmax = nonnegativeLimit(y[IQMAX]);
        const RealT xpiq  = q_pi_on_ * (inverseClamp(w[VT], Vmin_, Vmax_) - Kqp_ * eq);
        const RealT vpiq  = Math::clamp(Kqp_ * eq + xpiq, Vmin_, Vmax_);
        const RealT epiv  = q_pi_on_ * vpiq + v_ref_on_ * Math::clamp(w[QEXT] + Vref1_, Vmin_, Vmax_) - q_on_ * w[VT];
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
       * @brief Evaluate the Reeca equations.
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
      [[gnu::always_inline]] inline int Reeca<real_type>::evaluateInternalResidual(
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
        const value_type pref   = (ONE<RealT> + p_speed_on_ * w[OMEGA]) * scale * w[PREF];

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
        f[EPIV]   = -epiv + q_pi_on_ * vpiq + v_ref_on_ * Math::clamp(qext + Vref1_, Vmin_, Vmax_) - q_on_ * vmeas;
        f[RPORD]  = -rpord + fpord / (ONE<RealT> + Math::ramp(fpord / dPmax_ - ONE<RealT>) + Math::ramp(fpord / dPmin_ - ONE<RealT>));
        f[ILCAP]  = -ilcap + currentCapacity(Imax_, high);
        f[IQMAX]  = -iqmax + reactiveLimit(vmeas, ilcap);
        f[IPMAX]  = -ipmax + activeLimit(vmeas, ilcap);
        f[IQBASE] = -iqbase + Math::clamp(v_pi, -iq_limit, iq_limit);
        f[IQRAW]  = -iqraw + q_on_ * iqbase + q_off_ * qv + iqv;
        f[IQCMD]  = -iqcmd + Math::clamp(iqraw, -iq_limit, iq_limit);
        f[IPCMD]  = -ipcmd + Math::clamp(pord / vsafe, ZERO<RealT>, ip_limit);

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

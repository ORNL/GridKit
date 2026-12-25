/**
 * @file ReecbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a renewable energy electrical control.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REECB`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Reecb/Reecb.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor and set the selections.
       */
      template <typename RealT>
      void Reecb<RealT>::setDerivedParameters()
      {
        Trv   = std::max(Trv, TIME_CONSTANT_MINIMUM);
        Tp    = std::max(Tp, TIME_CONSTANT_MINIMUM);
        Tiq   = std::max(Tiq, TIME_CONSTANT_MINIMUM);
        Tpord = std::max(Tpord, TIME_CONSTANT_MINIMUM);

        pf_on    = ZERO<RealT>;
        q_on     = ZERO<RealT>;
        q_pi_on  = ZERO<RealT>;
        v_ref_on = ZERO<RealT>;
        pq_on    = ZERO<RealT>;
        if (PfFlag)
        {
          pf_on = ONE<RealT>;
        }
        if (QFlag)
        {
          q_on = ONE<RealT>;
        }
        if (QFlag && VFlag)
        {
          q_pi_on = ONE<RealT>;
        }
        if (QFlag && !VFlag)
        {
          v_ref_on = ONE<RealT>;
        }
        if (Pqflag)
        {
          pq_on = ONE<RealT>;
        }
        pf_off   = ONE<RealT> - pf_on;
        q_off    = ONE<RealT> - q_on;
        q_ref_on = ONE<RealT> - v_ref_on;
        pq_off   = ONE<RealT> - pq_on;
      }

      /**
       * @brief Check the rating, the voltage reference, the thresholds, the deadband, the gains and the limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Reecb<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(mva > ZERO<RealT>, "mva must be positive");
        checks.check(Vref0 > ZERO<RealT>, "Vref0 must be positive: a value from the operating point is not supported");
        checks.check(Vdip < Vup, "Vdip must be less than Vup");
        checks.check(dbd1 <= ZERO<RealT> && ZERO<RealT> <= dbd2, "dbd1 <= 0 <= dbd2 is required");
        checks.check(kqv >= ZERO<RealT>, "kqv must be nonnegative");
        checks.check(Iql1 <= Iqh1, "Iql1 must be less than or equal to Iqh1");
        checks.check(Qmin <= Qmax, "Qmin must be less than or equal to Qmax");
        checks.check(Kqp >= ZERO<RealT> && Kqi >= ZERO<RealT>, "Kqp and Kqi must be nonnegative");
        checks.check(Vmin <= Vmax, "Vmin must be less than or equal to Vmax");
        checks.check(Kvp >= ZERO<RealT> && Kvi >= ZERO<RealT>, "Kvp and Kvi must be nonnegative");
        checks.check(dPmin < ZERO<RealT> && ZERO<RealT> < dPmax, "dPmin < 0 < dPmax is required");
        checks.check(Pmin <= Pmax, "Pmin must be less than or equal to Pmax");
        checks.check(std::isfinite(Imax) && Imax > ZERO<RealT>, "Imax must be finite and positive");
      }

      /**
       * @brief Rate limited between a negative and a positive bound.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] rate Rate without the limits.
       * @param[in] lower Negative bound.
       * @param[in] upper Positive bound.
       * @return The limited rate.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Reecb<RealT>::aslew(T rate, RealT lower, RealT upper)
      {
        return rate / (ONE<RealT> + Math::ramp(rate / upper - ONE<RealT>) + Math::ramp(rate / lower - ONE<RealT>));
      }

      /**
       * @brief Rate of a state that stays within a band around zero.
       *
       * The rate passes within the band, and only when it points inward at
       * either bound.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] state State.
       * @param[in] rate Rate without the limits.
       * @param[in] band Half width of the band.
       * @return The limited rate.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Reecb<RealT>::awband(T state, T rate, T band)
      {
        const T above_min = Math::above(state, -band);
        const T below_max = Math::below(state, band);
        return (above_min * below_max + (ONE<RealT> - below_max) * Math::sigmoid(-rate)
                + (ONE<RealT> - above_min) * Math::sigmoid(rate))
               * rate;
      }

      /**
       * @brief Square root where positive and zero elsewhere, with a finite slope at zero.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] x Argument.
       * @return The smooth square root.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Reecb<RealT>::sqrtramp(T x)
      {
        const RealT root_width = ONE<RealT> / Math::MU<RealT>;
        const RealT knee       = CURRENT_CIRCLE_KNEE;

        const T absolute    = std::abs(x);
        const T normalizer  = absolute + knee;
        const T scaled_x    = absolute / normalizer;
        const T scaled_knee = knee / normalizer;
        const T magnitude   = normalizer * std::sqrt(scaled_x * scaled_x + scaled_knee * scaled_knee);
        const T half_sum    = HALF<RealT> * magnitude + HALF<RealT> * absolute;
        const T conjugate   = QUARTER<RealT> * knee * (knee / half_sum);
        const T hinged      = HALF<RealT> * x + HALF<RealT> * absolute + conjugate;
        // Dividing by the root keeps a large finite circle from overflowing
        return hinged / std::sqrt(hinged + root_width * root_width);
      }

      /**
       * @brief Difference of the squares of a limit and of a current, in factored form.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] limit Current limit.
       * @param[in] high Current of the axis with priority.
       * @return `limit`^2 - `high`^2.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Reecb<RealT>::circleSquare(RealT limit, T high)
      {
        return ((HALF<RealT> * limit - HALF<RealT> * high) * (HALF<RealT> * limit + HALF<RealT> * high)) * FOUR<RealT>;
      }

      /**
       * @brief Residuals of the measurements, of the reactive and active paths and of the current commands.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in ReecbInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in ReecbInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Reecb<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T vt   = u[VT_IN];
        const T pe   = u[P_IN];
        const T qgen = u[Q_IN];

        const T sdip     = Math::inside(vt, Vdip, Vup);
        const T verr     = Math::deadband2(Vref0 - y[VMEAS], dbd1, dbd2);
        const T q_pi     = Kqp * y[EQ] + y[XPIQ];
        const T v_pi     = Kvp * y[EPIV] + y[XPIV];
        const T fpord    = (u[PREF] - y[PORD]) / Tpord;
        // Selected before the factored square, so the inactive path never forms 0 * inf
        const T high     = pq_on * y[IPCMD] + pq_off * y[IQCMD];
        const T capacity = sqrtramp(circleSquare(Imax, high));
        const T iq_limit = pq_on * capacity + pq_off * Imax;
        const T ip_limit = pq_on * Imax + pq_off * capacity;

        f[VMEAS]  = -yp[VMEAS] + (vt - y[VMEAS]) / Trv;
        f[PMEAS]  = -yp[PMEAS] + q_ref_on * pf_on * (pe - y[PMEAS]) / Tp;
        f[XPIQ]   = -yp[XPIQ] + sdip * Math::antiwindup(q_pi, Kqi * y[EQ], Vmin, Vmax);
        f[XPIV]   = -yp[XPIV] + sdip * awband(v_pi, Kvi * y[EPIV], iq_limit);
        f[QV]     = -yp[QV] + q_off * sdip * (y[QREF] / y[VSAFE] - y[QV]) / Tiq;
        f[PORD]   = -yp[PORD] + sdip * Math::antiwindup(y[PORD], y[RPORD], Pmin, Pmax);
        f[VSAFE]  = -y[VSAFE] + Math::max(y[VMEAS], VMEAS_MINIMUM);
        f[SDIP]   = -y[SDIP] + sdip;
        f[IQV]    = -y[IQV] + Math::clamp(kqv * verr, Iql1, Iqh1);
        f[QREF]   = -y[QREF] + q_ref_on * (pf_on * y[PMEAS] * std::tan(u[PFAREF]) + pf_off * u[QEXT]);
        f[EQ]     = -y[EQ] + q_pi_on * (Math::clamp(y[QREF], Qmin, Qmax) - qgen);
        f[VPIQ]   = -y[VPIQ] + Math::clamp(q_pi, Vmin, Vmax);
        f[EPIV]   = -y[EPIV] + q_pi_on * y[VPIQ] + v_ref_on * Math::clamp(u[QEXT], Vmin, Vmax) - q_on * y[VMEAS];
        f[RPORD]  = -y[RPORD] + aslew(fpord, dPmin, dPmax);
        f[ILCAP]  = -y[ILCAP] + capacity;
        f[IQMAX]  = -y[IQMAX] + iq_limit;
        f[IPMAX]  = -y[IPMAX] + ip_limit;
        f[IQBASE] = -y[IQBASE] + Math::clamp(v_pi, -iq_limit, iq_limit);
        f[IQRAW]  = -y[IQRAW] + q_on * y[IQBASE] + q_off * y[QV] + y[IQV];
        f[IQCMD]  = -y[IQCMD] + Math::clamp(y[IQRAW], -iq_limit, iq_limit);
        f[IPCMD]  = -y[IPCMD] + Math::clamp(y[PORD] / y[VSAFE], ZERO<RealT>, ip_limit);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

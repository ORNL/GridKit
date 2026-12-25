/**
 * @file RepcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a renewable energy plant control.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REPCA`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Repca/Repca.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, and set the selections and the gains of the PI blocks.
       */
      template <typename RealT>
      void Repca<RealT>::setDerivedParameters()
      {
        Tfltr = std::max(Tfltr, TIME_CONSTANT_MINIMUM);
        Tfv   = std::max(Tfv, TIME_CONSTANT_MINIMUM);
        Tp    = std::max(Tp, TIME_CONSTANT_MINIMUM);
        Tlag  = std::max(Tlag, TIME_CONSTANT_MINIMUM);

        vcomp_on = ZERO<RealT>;
        ref_on   = ZERO<RealT>;
        freq_on  = ZERO<RealT>;
        if (VcompFlag)
        {
          vcomp_on = ONE<RealT>;
        }
        if (RefFlag)
        {
          ref_on = ONE<RealT>;
        }
        if (Freqflag)
        {
          freq_on = ONE<RealT>;
        }
        vcomp_off = ONE<RealT> - vcomp_on;
        ref_off   = ONE<RealT> - ref_on;

        // With a proportional gain the integrator tracks the limited output
        q_feedback_gain = ZERO<RealT>;
        q_integral_gain = Ki;
        if (Kp > ZERO<RealT>)
        {
          q_feedback_gain = Ki / Kp;
          q_integral_gain = ZERO<RealT>;
        }
        p_feedback_gain = ZERO<RealT>;
        p_integral_gain = Kig;
        if (Kpg > ZERO<RealT>)
        {
          p_feedback_gain = Kig / Kpg;
          p_integral_gain = ZERO<RealT>;
        }
      }

      /**
       * @brief Check the rating, the gains, the deadbands and the limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Repca<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(mva > ZERO<RealT>, "mva must be positive");
        checks.check(Kp >= ZERO<RealT>, "Kp must be nonnegative");
        checks.check(Kpg >= ZERO<RealT>, "Kpg must be nonnegative");
        checks.check(dbdlow <= ZERO<RealT> && ZERO<RealT> <= dbdupper, "dbdlow <= 0 <= dbdupper is required");
        checks.check(emin <= ZERO<RealT> && ZERO<RealT> <= emax, "emin <= 0 <= emax is required");
        checks.check(Qmin <= Qmax, "Qmin must be less than or equal to Qmax");
        checks.check(fdbd1 <= ZERO<RealT> && ZERO<RealT> <= fdbd2, "fdbd1 <= 0 <= fdbd2 is required");
        checks.check(Ddn >= ZERO<RealT>, "Ddn must be nonnegative");
        checks.check(Dup >= ZERO<RealT>, "Dup must be nonnegative");
        checks.check(femin <= ZERO<RealT> && ZERO<RealT> <= femax, "femin <= 0 <= femax is required");
        checks.check(Pmin <= Pmax, "Pmin must be less than or equal to Pmax");
      }

      /**
       * @brief Frequency response with one gain for each sign of the error.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] error Frequency error.
       * @param[in] down Gain for a negative error.
       * @param[in] up Gain for a positive error.
       * @return The response.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Repca<RealT>::droop(T error, RealT down, RealT up)
      {
        return error * (down + (up - down) * Math::sigmoid(error));
      }

      /**
       * @brief Residuals of the measurements, of the reactive and active loops and of the power commands.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in RepcaInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in RepcaInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Repca<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T vmag = u[V_IN];
        const T p    = u[P_IN];
        const T q    = u[Q_IN];

        // Squared magnitude of the voltage less the drop across Rc + j Xc, whose current has the square (p^2 + q^2) / v^2
        const T i2    = (p * p + q * q) / Math::max(vmag * vmag, V_MINIMUM * V_MINIMUM);
        const T vldc2 = vmag * vmag - TWO<RealT> * (Rc * p + Xc * q) + (Rc * Rc + Xc * Xc) * i2;
        T       vldc  = ZERO<RealT> * vldc2;
        if (vldc2 > ZERO<RealT>)
        {
          vldc = std::sqrt(vldc2);
        }

        const T sfrz      = Math::above(vmag, Vfrz);
        const T pfreq     = droop(y[EF], Ddn, Dup);
        const T q_pi_rate = q_feedback_gain * (y[QPI] - Math::clamp(y[XQPI], Qmin, Qmax))
                            + Math::antiwindup(y[XQPI], q_integral_gain * y[ERQLIM], Qmin, Qmax);
        const T p_pi_rate = p_feedback_gain * (y[PPI] - Math::clamp(y[XPPI], Pmin, Pmax))
                            + Math::antiwindup(y[XPPI], p_integral_gain * y[EPLIM], Pmin, Pmax);

        f[VMEAS]  = -yp[VMEAS] + ref_on * (y[VCTRL] - y[VMEAS]) / Tfltr;
        f[QMEAS]  = -yp[QMEAS] + ref_off * (q - y[QMEAS]) / Tfltr;
        f[XQPI]   = -yp[XQPI] + sfrz * q_pi_rate;
        f[XQLAG]  = -yp[XQLAG] + (y[QPI] - y[XQLAG]) / Tfv;
        f[PMEAS]  = -yp[PMEAS] + freq_on * (p - y[PMEAS]) / Tp;
        f[XPPI]   = -yp[XPPI] + p_pi_rate;
        f[XPLAG]  = -yp[XPLAG] + (y[PPI] - y[XPLAG]) / Tlag;
        f[VLDC]   = -y[VLDC] + vldc;
        f[VDROOP] = -y[VDROOP] + vmag + Kc * q;
        f[VCTRL]  = -y[VCTRL] + vcomp_on * y[VLDC] + vcomp_off * y[VDROOP];
        f[SFRZ]   = -y[SFRZ] + sfrz;
        f[ERQ]    = -y[ERQ] + ref_on * (u[VREF] - y[VMEAS]) + ref_off * (u[QREF] - y[QMEAS]);
        f[ERQDB]  = -y[ERQDB] + Math::deadband2(y[ERQ], dbdlow, dbdupper);
        f[ERQLIM] = -y[ERQLIM] + Math::clamp(y[ERQDB], emin, emax);
        f[QPI]    = -y[QPI] + Math::clamp(Kp * y[ERQLIM] + y[XQPI], Qmin, Qmax);
        f[QEXT]   = -Tfv * (y[QEXT] - y[XQLAG]) + Tft * (y[QPI] - y[XQLAG]);
        f[EF]     = -y[EF] + Math::deadband2(u[FREQREF] - u[OMEGA], fdbd1, fdbd2);
        f[EP]     = -y[EP] + freq_on * (u[PREF] - y[PMEAS] + pfreq);
        f[EPLIM]  = -y[EPLIM] + Math::clamp(y[EP], femin, femax);
        f[PPI]    = -y[PPI] + Math::clamp(Kpg * y[EPLIM] + y[XPPI], Pmin, Pmax);
        f[PEXT]   = -y[PEXT] + freq_on * y[XPLAG];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

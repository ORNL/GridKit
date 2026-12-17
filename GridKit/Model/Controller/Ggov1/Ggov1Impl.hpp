/**
 * @file Ggov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a general purpose turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/GGOV1`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Ggov1/Ggov1.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, set the selections, the tracking rates and the speed terms.
       */
      template <typename RealT>
      void Ggov1<RealT>::setDerivedParameters()
      {
        Tpelec = std::max(Tpelec, TIME_CONSTANT_MINIMUM);
        Tdgov  = std::max(Tdgov, TIME_CONSTANT_MINIMUM);
        Tact   = std::max(Tact, TIME_CONSTANT_MINIMUM);
        Tb     = std::max(Tb, TIME_CONSTANT_MINIMUM);
        Tfload = std::max(Tfload, TIME_CONSTANT_MINIMUM);
        Ta     = std::max(Ta, TIME_CONSTANT_MINIMUM);
        Tsb    = std::max(Tsb, TIME_CONSTANT_MINIMUM);

        pe_on       = ZERO<RealT>;
        valve_on    = ZERO<RealT>;
        fuel_on     = ZERO<RealT>;
        pmeas_on    = ZERO<RealT>;
        speed_on    = ZERO<RealT>;
        acc_on      = ZERO<RealT>;
        gov_int_on  = ZERO<RealT>;
        load_int_on = ZERO<RealT>;
        gov_track   = ZERO<RealT>;
        load_track  = ZERO<RealT>;
        if (Rselect == ELECTRICAL_DROOP)
        {
          pe_on = ONE<RealT>;
        }
        if (Rselect == VALVE_DROOP)
        {
          valve_on = ONE<RealT>;
        }
        if (Rselect == FUEL_DROOP)
        {
          fuel_on = ONE<RealT>;
        }
        if (Rselect == ELECTRICAL_DROOP || Kimw > ZERO<RealT> || Kimw < ZERO<RealT>)
        {
          pmeas_on = ONE<RealT>;
        }
        if (Flag)
        {
          speed_on = ONE<RealT>;
        }
        if (Ka > ZERO<RealT>)
        {
          acc_on = ONE<RealT>;
        }
        if (Kpgov > ZERO<RealT>)
        {
          gov_track = Kigov / Kpgov;
        }
        else
        {
          gov_int_on = ONE<RealT>;
        }
        if (Kpload > ZERO<RealT>)
        {
          load_track = Kiload / Kpload;
        }
        else
        {
          load_int_on = ONE<RealT>;
        }

        dm_exhaust = std::min(Dm, ZERO<RealT>);
        dm_turbine = std::max(Dm, ZERO<RealT>);
      }

      /**
       * @brief Check the rating, the droop selection, the gains and the limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Ggov1<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(FUEL_DROOP <= Rselect && Rselect <= ELECTRICAL_DROOP, "Rselect must be 1, 0, -1 or -2");
        checks.check(R >= ZERO<RealT>, "R must be nonnegative");
        checks.check(Kpgov >= ZERO<RealT> && Kigov >= ZERO<RealT>, "Kpgov and Kigov must be nonnegative");
        checks.check(Kpload >= ZERO<RealT> && Kiload >= ZERO<RealT>, "Kpload and Kiload must be nonnegative");
        checks.check(Kturb > ZERO<RealT>, "Kturb must be positive");
        checks.check(Tc >= ZERO<RealT> && Tsa >= ZERO<RealT>, "Tc and Tsa must be nonnegative");
        checks.check(Teng <= ZERO<RealT>, "Teng must be zero: a transport delay is not supported");
        checks.check(Ka >= ZERO<RealT>, "Ka must be nonnegative");
        checks.check(Minerr <= Maxerr, "Minerr must be less than or equal to Maxerr");
        checks.check(Vmin <= Vmax, "Vmin must be less than or equal to Vmax");
        checks.check(Rclose < ZERO<RealT> && ZERO<RealT> < Ropen, "Rclose < 0 < Ropen is required");
        checks.check(Db >= ZERO<RealT>, "Db must be nonnegative");
      }

      /**
       * @brief Residuals of the governor, of the load and acceleration limiters, of the fuel command and of the turbine.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Ggov1InternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Ggov1Inputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Ggov1<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T speed    = u[OMEGA];
        const T feedback = pe_on * y[PMEAS] + valve_on * y[XACT] + fuel_on * y[FSR];
        const T fuel     = y[XACT] * (ONE<RealT> + speed_on * speed);
        const T exhaust  = fuel * std::pow(Math::max(ONE<RealT> + speed, SPEED_FACTOR_MINIMUM), dm_exhaust);
        const T sensed   = y[XTEMP] + (Tsa / Tsb) * (exhaust - y[XTEMP]);
        const T ld_error = (Ldref + u[PAUX]) / Kturb + Wfnl - y[XLOAD];
        // The acceleration limiter bounds the rate of the fuel command
        const T accel    = Ka * Aset - (Ka / Ta) * (speed - y[XACC]);
        const T order    = acc_on * y[XFSR] + (ONE<RealT> - acc_on) * y[FSRD];

        f[PMEAS]  = -yp[PMEAS] + pmeas_on * (u[P] - y[PMEAS]) / Tpelec;
        f[XD]     = -yp[XD] + (y[EG] - y[XD]) / Tdgov;
        f[XI]     = -yp[XI] + gov_track * (y[FSR] - y[XI]) + gov_int_on * Kigov * y[EG];
        f[XACT]   = -yp[XACT] + Math::clamp((y[FSR] - y[XACT]) / Tact, Rclose, Ropen);
        f[XTURB]  = -yp[XTURB] + (fuel - y[XTURB]) / Tb;
        f[XTEMP]  = -yp[XTEMP] + (exhaust - y[XTEMP]) / Tsb;
        f[XLOAD]  = -yp[XLOAD] + (sensed - y[XLOAD]) / Tfload;
        f[XLDINT] = -yp[XLDINT] + load_track * (y[FSR] - y[XLDINT]) + load_int_on * Kiload * ld_error;
        f[XMW]    = -yp[XMW] + Math::antiwindup(y[XMW], Kimw * (u[PMWSET] - y[PMEAS]), -SUPERVISORY_LIMIT * R, SUPERVISORY_LIMIT * R);
        f[XACC]   = -yp[XACC] + acc_on * (speed - y[XACC]) / Ta;
        f[XFSR]   = -yp[XFSR] + acc_on * Math::min((y[FSRD] - y[XFSR]) / TIME_CONSTANT_MINIMUM, accel);
        f[EG]     = -y[EG] + Math::clamp(Math::deadband2(u[PREF] + y[XMW] - speed - R * feedback, -Db, Db), Minerr, Maxerr);
        f[FSRN]   = -y[FSRN] + Kpgov * y[EG] + y[XI] + (Kdgov / Tdgov) * (y[EG] - y[XD]);
        f[FSRT]   = -y[FSRT] + Kpload * ld_error + y[XLDINT];
        f[FSRD]   = -y[FSRD] + Math::clamp(Math::min(y[FSRN], y[FSRT]), Vmin, Vmax);
        f[FSR]    = -y[FSR] + Math::clamp(order, Vmin, Vmax);
        f[PMECH]  = -y[PMECH] + Kturb * (y[XTURB] + (Tc / Tb) * (fuel - y[XTURB]) - Wfnl) - dm_turbine * speed;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

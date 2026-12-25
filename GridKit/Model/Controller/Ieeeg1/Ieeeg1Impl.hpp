/**
 * @file Ieeeg1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE type 1 steam turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/IEEEG1`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, and set the gain curve and the lead-lag gain. A gain curve of zeros selects no curve.
       */
      template <typename RealT>
      void Ieeeg1<RealT>::setDerivedParameters()
      {
        T1 = std::max(T1, TIME_CONSTANT_MINIMUM);
        T3 = std::max(T3, TIME_CONSTANT_MINIMUM);
        T4 = std::max(T4, TIME_CONSTANT_MINIMUM);
        T5 = std::max(T5, TIME_CONSTANT_MINIMUM);
        T6 = std::max(T6, TIME_CONSTANT_MINIMUM);
        T7 = std::max(T7, TIME_CONSTANT_MINIMUM);

        Gv  = {Gv1, Gv2, Gv3, Gv4, Gv5, Gv6};
        Pgv = {Pgv1, Pgv2, Pgv3, Pgv4, Pgv5, Pgv6};

        const auto nonzero = [](RealT value)
        { return std::abs(value) > ZERO<RealT>; };
        curve_on = ZERO<RealT>;
        slope    = {};
        if (std::ranges::any_of(Gv, nonzero) || std::ranges::any_of(Pgv, nonzero))
        {
          curve_on = ONE<RealT>;
          for (size_t k = 0; k < slope.size(); ++k)
          {
            slope[k] = (Pgv[k + 1] - Pgv[k]) / (Gv[k + 1] - Gv[k]);
          }
        }

        leadlag_gain = T2 / T1;
      }

      /**
       * @brief Check the rating, the rate and output limits, the deadbands and the gain curve.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Ieeeg1<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(T2 >= ZERO<RealT>, "T2 must be nonnegative");
        checks.check(Uc < ZERO<RealT> && ZERO<RealT> < Uo, "Uc < 0 < Uo is required");
        checks.check(Pmin <= Pmax, "Pmin must be less than or equal to Pmax");
        checks.check(db1 >= ZERO<RealT>, "db1 must be nonnegative");
        checks.check(std::abs(Eps) <= ZERO<RealT>, "Eps must be zero: hysteresis is not supported");
        checks.check(std::abs(db2) <= ZERO<RealT>, "db2 must be zero: backlash is not supported");
        if (curve_on > ZERO<RealT>)
        {
          for (size_t k = 1; k < CURVE_POINTS; ++k)
          {
            checks.check(Gv[k - 1] < Gv[k], "Gv points must be strictly increasing");
            checks.check(Pgv[k - 1] <= Pgv[k], "Pgv points must be nondecreasing");
          }
          checks.check(Pgv.front() >= ZERO<RealT>, "Pgv points must be nonnegative");
        }
      }

      /**
       * @brief Flow of the gain curve at a governor output, or the governor output without a curve.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] pgv Governor output.
       * @return The flow.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Ieeeg1<RealT>::gainCurve(T pgv) const
      {
        // Each segment rises at its slope between its points
        const T flow = Pgv[0]
                       + slope[0] * (Math::ramp(pgv - Gv[0]) - Math::ramp(pgv - Gv[1]))
                       + slope[1] * (Math::ramp(pgv - Gv[1]) - Math::ramp(pgv - Gv[2]))
                       + slope[2] * (Math::ramp(pgv - Gv[2]) - Math::ramp(pgv - Gv[3]))
                       + slope[3] * (Math::ramp(pgv - Gv[3]) - Math::ramp(pgv - Gv[4]))
                       + slope[4] * (Math::ramp(pgv - Gv[4]) - Math::ramp(pgv - Gv[5]));
        return curve_on * flow + (ONE<RealT> - curve_on) * pgv;
      }

      /**
       * @brief Residuals of the governor, of the four turbine stages and of the two shaft powers.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Ieeeg1InternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Ieeeg1Inputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Ieeeg1<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        f[PGV]      = -yp[PGV] + Math::antiwindup(y[PGV], y[RG], Pmin, Pmax);
        f[XLL]      = -yp[XLL] + (K * y[OMEGADB] - y[XLL]) / T1;
        f[X4]       = -yp[X4] + (y[PGVNL] - y[X4]) / T4;
        f[X5]       = -yp[X5] + (y[X4] - y[X5]) / T5;
        f[X6]       = -yp[X6] + (y[X5] - y[X6]) / T6;
        f[X7]       = -yp[X7] + (y[X6] - y[X7]) / T7;
        f[OMEGADB]  = -y[OMEGADB] + Math::deadband1(u[OMEGA], -db1, db1);
        f[YOMEGA]   = -y[YOMEGA] + y[XLL] + leadlag_gain * (K * y[OMEGADB] - y[XLL]);
        f[EG]       = -y[EG] + u[PREF] + u[PAUX] - y[YOMEGA] - y[PGV];
        f[RG]       = -y[RG] + Math::clamp(y[EG] / T3, Uc, Uo);
        f[PGVNL]    = -y[PGVNL] + gainCurve(y[PGV]);
        f[PMECH_HP] = -y[PMECH_HP] + K1 * y[X4] + K3 * y[X5] + K5 * y[X6] + K7 * y[X7];
        f[PMECH_LP] = -y[PMECH_LP] + K2 * y[X4] + K4 * y[X5] + K6 * y[X6] + K8 * y[X7];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

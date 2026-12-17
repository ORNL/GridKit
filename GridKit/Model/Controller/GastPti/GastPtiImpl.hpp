/**
 * @file GastPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a gas turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/GASTPTI`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/GastPti/GastPti.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise `T1`, `T2` and `T3` to their floor, and select the valve.
       */
      template <typename RealT>
      void GastPti<RealT>::setDerivedParameters()
      {
        T1 = std::max(T1, TIME_CONSTANT_MINIMUM);
        T2 = std::max(T2, TIME_CONSTANT_MINIMUM);
        T3 = std::max(T3, TIME_CONSTANT_MINIMUM);

        valve_on = ZERO<RealT>;
        if (Vmin < Vmax)
        {
          valve_on = ONE<RealT>;
        }
      }

      /**
       * @brief Check the rating, the droop, the temperature limit and its gain, the valve limits and the damping.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void GastPti<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(std::isfinite(R) && R > ZERO<RealT>, "R must be finite and positive");
        checks.check(std::isfinite(At) && At >= ZERO<RealT>, "At must be finite and nonnegative");
        checks.check(std::isfinite(Kt) && Kt >= ZERO<RealT>, "Kt must be finite and nonnegative");
        checks.check(std::isfinite(Vmin) && std::isfinite(Vmax) && Vmin <= Vmax,
                     "Vmin and Vmax must be finite, with Vmin less than or equal to Vmax");
        checks.check(std::isfinite(Dturb) && Dturb >= ZERO<RealT>, "Dturb must be finite and nonnegative");
      }

      /**
       * @brief Residuals of the fuel system, of the fuel demands and of the mechanical power.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in GastPtiInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in GastPtiInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void GastPti<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        f[XVALVE] = -yp[XVALVE] + valve_on * Math::antiwindup(y[XVALVE], y[VLV] - y[XVALVE], Vmin, Vmax) / T1;
        f[XFLOW]  = -yp[XFLOW] + (-y[XFLOW] + y[XVALVE]) / T2;
        f[XTEMP]  = -yp[XTEMP] + (-y[XTEMP] + y[XFLOW]) / T3;
        f[VLOAD]  = -u[OMEGA] + R * (u[PREF] - y[VLOAD]);
        f[VTEMP]  = -y[VTEMP] + At + Kt * (At - y[XTEMP]);
        f[VLV]    = -y[VLV] + Math::min(y[VLOAD], y[VTEMP]);
        f[PMECH]  = -y[PMECH] + y[XFLOW] - Dturb * u[OMEGA];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

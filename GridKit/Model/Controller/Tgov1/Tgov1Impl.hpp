/**
 * @file Tgov1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a steam turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/Tgov1`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Tgov1/Tgov1.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise `T1` and `T3` to their floor.
       */
      template <typename RealT>
      void Tgov1<RealT>::setDerivedParameters()
      {
        T1 = std::max(T1, TIME_CONSTANT_MINIMUM);
        T3 = std::max(T3, TIME_CONSTANT_MINIMUM);
      }

      /**
       * @brief Check the rating, the droop and the valve limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Tgov1<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(std::abs(R) > ZERO<RealT>, "R must be nonzero");
        checks.check(Pvmin <= Pvmax, "Pvmin must be less than or equal to Pvmax");
      }

      /**
       * @brief Residuals of the turbine, of the valve and of the mechanical power.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Tgov1InternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Tgov1Inputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Tgov1<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        f[PTX] = -yp[PTX] - (y[PTX] - y[PV] - T2 * yp[PV]) / T3;
        f[PV]  = -yp[PV] + valveRate(y[PV], u[PREF], u[OMEGA], R, Pvmin, Pvmax, T1);
        f[PM]  = -y[PM] + y[PTX] - Dt * u[OMEGA];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

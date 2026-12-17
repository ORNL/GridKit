/**
 * @file Exst1PtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a static excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/EXST1-PTI`.
 */

#pragma once

#include <algorithm>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Exst1Pti/Exst1Pti.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor.
       */
      template <typename RealT>
      void Exst1Pti<RealT>::setDerivedParameters()
      {
        Tr = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Tb = std::max(Tb, TIME_CONSTANT_MINIMUM);
        Ta = std::max(Ta, TIME_CONSTANT_MINIMUM);
        Tf = std::max(Tf, TIME_CONSTANT_MINIMUM);
      }

      /**
       * @brief Check the gains and the limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Exst1Pti<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(Tc >= ZERO<RealT>, "Tc must be nonnegative");
        checks.check(Kc >= ZERO<RealT> && Kf >= ZERO<RealT>, "Kc and Kf must be nonnegative");
        checks.check(Vimin <= Vimax, "Vimin must be less than or equal to Vimax");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
      }

      /**
       * @brief Residuals of the voltage sensing, of the lead-lag, of the regulator, of the stabilizing feedback and of the field voltage.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Exst1PtiInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Exst1PtiInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Exst1Pti<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T vf   = (Kf / Tf) * (y[VA] - y[XF]);
        const T vll  = y[XLL] + (Tc / Tb) * (y[VI] - y[XLL]);
        const T drop = Kc * u[IFD];

        f[VC]  = -yp[VC] + (u[VT] - y[VC]) / Tr;
        f[XLL] = -yp[XLL] + (y[VI] - y[XLL]) / Tb;
        f[VA]  = -yp[VA] + (Ka * vll - y[VA]) / Ta;
        f[XF]  = -yp[XF] + (y[VA] - y[XF]) / Tf;
        f[VI]  = -y[VI] + Math::clamp(u[VREF] + u[VS] + u[VUEL] + u[VOEL] - y[VC] - vf, Vimin, Vimax);
        f[EFD] = -y[EFD] + Math::clamp(y[VA], u[VT] * Vrmin - drop, u[VT] * Vrmax - drop);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

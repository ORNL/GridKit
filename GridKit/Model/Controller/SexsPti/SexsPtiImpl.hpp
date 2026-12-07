/**
 * @file SexsPtiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a simplified excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/SexsPti/SexsPti.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief No parameter is derived.
       */
      template <typename RealT>
      void SexsPti<RealT>::setDerivedParameters()
      {
      }

      /**
       * @brief Check the time constants, the gain and the field voltage limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void SexsPti<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Ta >= ZERO<RealT>, "Ta must be nonnegative");
        checks.check(Tb > ZERO<RealT>, "Tb must be positive");
        checks.check(Te > ZERO<RealT>, "Te must be positive");
        checks.check(K > ZERO<RealT>, "K must be positive");
        checks.check(Efdmin < Efdmax, "Efdmin must be less than Efdmax");
      }

      /**
       * @brief Residuals of the lead-lag block, of the field voltage and of the voltage error.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in SexsPtiInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in SexsPtiInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void SexsPti<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T lead = -y[VR] + Ta * y[VTR];

        f[VR]  = -yp[VR] + lead / Tb - y[VTR];
        f[EFD] = -yp[EFD] + Math::antiwindup(y[EFD], (-y[EFD] + (K / Tb) * lead) / Te, Efdmin, Efdmax);
        f[VTR] = -y[VTR] - u[VT] + u[VREF] + u[VS] + u[VUEL] + u[VOEL];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

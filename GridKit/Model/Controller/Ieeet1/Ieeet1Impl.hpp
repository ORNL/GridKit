/**
 * @file Ieeet1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE type 1 excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/IEEET1`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Ieeet1/Ieeet1.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, select the speed multiplier and set the saturation coefficients.
       *
       * Absent or inconsistent saturation data leaves `SA` and `SB` zero.
       */
      template <typename RealT>
      void Ieeet1<RealT>::setDerivedParameters()
      {
        Tr = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Ta = std::max(Ta, TIME_CONSTANT_MINIMUM);
        Te = std::max(Te, TIME_CONSTANT_MINIMUM);
        Tf = std::max(Tf, TIME_CONSTANT_MINIMUM);

        spd_on = ZERO<RealT>;
        if (Ispdlim)
        {
          spd_on = ONE<RealT>;
        }

        SA = ZERO<RealT>;
        SB = ZERO<RealT>;

        const bool ordered = (E2 > E1 && Se2 > Se1) || (E2 < E1 && Se2 < Se1);
        if (!ordered || E1 <= ZERO<RealT> || E2 <= ZERO<RealT> || Se1 < ZERO<RealT> || Se2 < ZERO<RealT>)
        {
          return;
        }
        if (Se1 <= ZERO<RealT>)
        {
          SA = E1;
          SB = Se2 * E2 / ((E2 - E1) * (E2 - E1));
          return;
        }
        if (Se2 <= ZERO<RealT>)
        {
          SA = E2;
          SB = Se1 * E1 / ((E1 - E2) * (E1 - E2));
          return;
        }
        const RealT C = std::sqrt(Se2 * E2 / (Se1 * E1));
        SA            = (C * E1 - E2) / (C - ONE<RealT>);
        SB            = Se1 * E1 / ((E1 - SA) * (E1 - SA));
      }

      /**
       * @brief Check the gains, the regulator limits and the saturation data.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Ieeet1<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(std::abs(Ke) > ZERO<RealT>, "Ke must be nonzero: a value from the operating point is not supported");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        if (std::abs(Se1) > ZERO<RealT> || std::abs(Se2) > ZERO<RealT>)
        {
          checks.check(E1 > ZERO<RealT> && E2 > ZERO<RealT>, "E1 and E2 must be positive with saturation");
          checks.check(Se1 >= ZERO<RealT> && Se2 >= ZERO<RealT>, "Se1 and Se2 must be nonnegative with saturation");
          checks.check((E2 > E1 && Se2 > Se1) || (E2 < E1 && Se2 < Se1),
                       "E1, E2 and Se1, Se2 must be ordered consistently");
        }
      }

      /**
       * @brief Residuals of the voltage sensing, of the regulator, of the exciter and of the stabilizing feedback.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Ieeet1InternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Ieeet1Inputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Ieeet1<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        f[VTS]  = -yp[VTS] + (u[VT] - y[VTS]) / Tr;
        f[VR]   = -yp[VR] + Math::antiwindup(y[VR], (-y[VR] + Ka * y[VTR]) / Ta, Vrmin, Vrmax);
        f[EFDP] = -yp[EFDP] + (y[VR] - y[VE] - Ke * y[EFDP]) / Te;
        f[VFX]  = -yp[VFX] + y[VF] / Tf;
        f[VTR]  = -y[VTS] + u[VREF] + u[VS] + u[VUEL] + u[VOEL] - y[VTR] - y[VF];
        f[VF]   = -Tf * (y[VF] + y[VFX]) + Kf * y[EFDP];
        f[VE]   = -y[VE] + y[KSAT];
        f[EFD]  = -y[EFD] + y[EFDP] + u[OMEGA] * y[EFDP] * spd_on;
        f[KSAT] = -y[KSAT] + SB * Math::qramp(y[EFDP] - SA);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

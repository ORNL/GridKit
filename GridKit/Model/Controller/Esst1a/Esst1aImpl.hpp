/**
 * @file Esst1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE type ST1A excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESST1A`.
 */

#pragma once

#include <algorithm>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Esst1a/Esst1a.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor and set the selections.
       */
      template <typename RealT, typename IdxT>
      void Esst1a<RealT, IdxT>::setDerivedParameters()
      {
        Tr  = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Tb  = std::max(Tb, TIME_CONSTANT_MINIMUM);
        Tb1 = std::max(Tb1, TIME_CONSTANT_MINIMUM);
        Ta  = std::max(Ta, TIME_CONSTANT_MINIMUM);
        Tf  = std::max(Tf, TIME_CONSTANT_MINIMUM);

        uel_on     = ZERO<RealT>;
        uel_in_on  = ZERO<RealT>;
        uel_out_on = ZERO<RealT>;
        vs_on      = ZERO<RealT>;
        vs_out_on  = ZERO<RealT>;
        if (UEL == SUMMING_UEL)
        {
          uel_on = ONE<RealT>;
        }
        if (UEL == INPUT_GATE_UEL)
        {
          uel_in_on = ONE<RealT>;
        }
        if (UEL == OUTPUT_GATE_UEL)
        {
          uel_out_on = ONE<RealT>;
        }
        if (VOS == ERROR_VOS)
        {
          vs_on = ONE<RealT>;
        }
        if (VOS == OUTPUT_VOS)
        {
          vs_out_on = ONE<RealT>;
        }
      }

      /**
       * @brief Check the gains, the limits and the input selections.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT, typename IdxT>
      void Esst1a<RealT, IdxT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(Tc >= ZERO<RealT> && Tc1 >= ZERO<RealT>, "Tc and Tc1 must be nonnegative");
        checks.check(Kc >= ZERO<RealT> && Kf >= ZERO<RealT> && Klr >= ZERO<RealT>, "Kc, Kf and Klr must be nonnegative");
        checks.check(Vimin <= Vimax, "Vimin must be less than or equal to Vimax");
        checks.check(Vamin <= Vamax, "Vamin must be less than or equal to Vamax");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL <= OUTPUT_GATE_UEL, "UEL must be 0, 1, 2 or 3");
        checks.check(VOS == ERROR_VOS || VOS == OUTPUT_VOS, "VOS must be 1 or 2");
      }

      /**
       * @brief Residuals of the voltage sensing, of the lead-lags, of the regulator, of the stabilizing feedback, of the limiters and of the field voltage.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Esst1aInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Esst1aInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT, typename IdxT>
      template <typename T>
      [[gnu::always_inline]] void Esst1a<RealT, IdxT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T vf   = (Kf / Tf) * (y[VG] - y[XF]);
        const T ve   = Math::clamp(u[VREF] - y[VC] - vf + vs_on * u[VS] + uel_on * u[VUEL], Vimin, Vimax);
        const T vll1 = y[XLL1] + (Tc1 / Tb1) * (y[VLL] - y[XLL1]);
        const T vr   = y[VA] + vs_out_on * u[VS] - Klr * Math::ramp(u[IFD] - Ilr);

        f[VC]   = -yp[VC] + (u[VT] - y[VC]) / Tr;
        f[XLL]  = -yp[XLL] + (y[VI] - y[XLL]) / Tb;
        f[XLL1] = -yp[XLL1] + (y[VLL] - y[XLL1]) / Tb1;
        f[VA]   = -yp[VA] + Math::antiwindup(y[VA], Ka * vll1 - y[VA], Vamin, Vamax) / Ta;
        f[XF]   = -yp[XF] + (y[VG] - y[XF]) / Tf;
        f[VI]   = -y[VI] + ve + uel_in_on * Math::ramp(u[VUEL] - ve);
        f[VLL]  = -y[VLL] + y[XLL] + (Tc / Tb) * (y[VI] - y[XLL]);
        f[VG]   = -y[VG] + Math::min(vr + uel_out_on * Math::ramp(u[VUEL] - vr), u[VOEL]);
        f[EFD]  = -y[EFD] + Math::max(u[VT] * Vrmin, Math::min(y[VG], u[VT] * Vrmax - Kc * u[IFD]));
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

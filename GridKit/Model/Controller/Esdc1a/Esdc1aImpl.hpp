/**
 * @file Esdc1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE type DC1A excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESDC1A`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Esdc1a/Esdc1a.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, set the selections and set the saturation coefficients.
       *
       * Absent or inconsistent saturation data leaves `SA` and `SB` zero.
       */
      template <typename RealT, typename IdxT>
      void Esdc1a<RealT, IdxT>::setDerivedParameters()
      {
        Tr  = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Ta  = std::max(Ta, TIME_CONSTANT_MINIMUM);
        Tb  = std::max(Tb, TIME_CONSTANT_MINIMUM);
        Te  = std::max(Te, TIME_CONSTANT_MINIMUM);
        Tf1 = std::max(Tf1, TIME_CONSTANT_MINIMUM);

        spd_on = ZERO<RealT>;
        uel_on = ZERO<RealT>;
        lim_on = ZERO<RealT>;
        if (Spdmlt)
        {
          spd_on = ONE<RealT>;
        }
        if (UEL >= SUMMING_UEL)
        {
          uel_on = ONE<RealT>;
        }
        if (exclim)
        {
          lim_on = ONE<RealT>;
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
       * @brief Check the gains, the regulator limits, the limiter selection and the saturation data.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT, typename IdxT>
      void Esdc1a<RealT, IdxT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Ka > ZERO<RealT>, "Ka must be positive");
        checks.check(std::abs(Ke) > ZERO<RealT>, "Ke must be nonzero: a value from the operating point is not supported");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        checks.check(UEL <= MAX_UEL, "UEL must be 0, 1, 2 or 3");
        if (std::abs(Se1) > ZERO<RealT> || std::abs(Se2) > ZERO<RealT>)
        {
          checks.check(E1 > ZERO<RealT> && E2 > ZERO<RealT>, "E1 and E2 must be positive with saturation");
          checks.check(Se1 >= ZERO<RealT> && Se2 >= ZERO<RealT>, "Se1 and Se2 must be nonnegative with saturation");
          checks.check((E2 > E1 && Se2 > Se1) || (E2 < E1 && Se2 < Se1),
                       "E1, E2 and Se1, Se2 must be ordered consistently");
        }
      }

      /**
       * @brief Rate of a state that stays above a lower limit.
       *
       * The rate passes above the limit, and only when positive at it.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] x State.
       * @param[in] f Rate without the limit.
       * @param[in] xmin Lower limit.
       * @return The limited rate.
       */
      template <typename RealT, typename IdxT>
      template <typename T>
      [[gnu::always_inline]] T Esdc1a<RealT, IdxT>::awmin(T x, T f, RealT xmin)
      {
        const T above = Math::above(x, xmin);
        return (above + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Residuals of the voltage sensing, of the lead-lag, of the regulator, of the exciter and of the stabilizing feedback.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Esdc1aInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Esdc1aInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT, typename IdxT>
      template <typename T>
      [[gnu::always_inline]] void Esdc1a<RealT, IdxT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T rate         = (y[VR] - y[VFE]) / Te;
        const T limited_rate = (ONE<RealT> - lim_on) * rate + lim_on * awmin(y[EFDP], rate, ZERO<RealT>);

        f[EFDP] = -yp[EFDP] + limited_rate;
        f[VC]   = -yp[VC] + (u[VT] - y[VC]) / Tr;
        f[VR]   = -yp[VR] + Math::antiwindup(y[VR], -y[VR] + Ka * y[VHV], Vrmin, Vrmax) / Ta;
        f[VF]   = -yp[VF] + (-y[VF] + Kf * limited_rate) / Tf1;
        f[XLL]  = -yp[XLL] + (y[EV] - y[XLL]) / Tb;
        f[EV]   = -y[EV] + u[VREF] + u[VS] + uel_on * u[VUEL] - y[VC] - y[VF];
        f[VLL]  = -y[VLL] + y[XLL] + (Tc / Tb) * (y[EV] - y[XLL]);
        f[VHV]  = -y[VHV] + uel_on * y[VLL] + (ONE<RealT> - uel_on) * Math::max(y[VLL], u[VUEL]);
        f[SE]   = -y[SE] + SB * Math::qramp(y[EFDP] - SA);
        f[VFE]  = -y[VFE] + Ke * y[EFDP] + y[SE];
        f[EFD]  = -y[EFD] + (ONE<RealT> + spd_on * u[OMEGA]) * y[EFDP];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

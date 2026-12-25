/**
 * @file HygovImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a hydro turbine governor.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Governor/HYGOV`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Hygov/Hygov.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor, and set the gain curve and the lead-lag gain. A gain curve of zeros selects the default curve.
       */
      template <typename RealT>
      void Hygov<RealT>::setDerivedParameters()
      {
        Tr  = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Tf  = std::max(Tf, TIME_CONSTANT_MINIMUM);
        Tg  = std::max(Tg, TIME_CONSTANT_MINIMUM);
        Tw  = std::max(Tw, TIME_CONSTANT_MINIMUM);
        Tnp = std::max(Tnp, TIME_CONSTANT_MINIMUM);

        Gv  = {Gv0, Gv1, Gv2, Gv3, Gv4, Gv5};
        Pgv = {Pgv0, Pgv1, Pgv2, Pgv3, Pgv4, Pgv5};

        const auto nonzero = [](RealT value)
        { return std::abs(value) > ZERO<RealT>; };

        if (std::ranges::none_of(Gv, nonzero) && std::ranges::none_of(Pgv, nonzero))
        {
          Gv  = DEFAULT_CURVE;
          Pgv = DEFAULT_CURVE;
        }

        leadlag_gain = Tn / Tnp;
      }

      /**
       * @brief Check the rating, the droops, the limits, the deadbands, the head and the gain curve.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Hygov<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Trate > ZERO<RealT>, "Trate must be positive");
        checks.check(Rtemp > ZERO<RealT>, "Rtemp must be positive");
        checks.check(Tn >= ZERO<RealT>, "Tn must be nonnegative");
        checks.check(Velm >= ZERO<RealT>, "Velm must be nonnegative");
        checks.check(Gmin < Gmax, "Gmin must be less than Gmax");
        checks.check(At > ZERO<RealT>, "At must be positive");
        checks.check(Dturb >= ZERO<RealT>, "Dturb must be nonnegative");
        checks.check(db1 >= ZERO<RealT>, "db1 must be nonnegative");
        checks.check(std::abs(db2) <= ZERO<RealT>, "db2 must be zero: backlash is not supported");
        checks.check(Hdam > ZERO<RealT>, "Hdam must be positive");
        for (size_t k = 1; k < CURVE_POINTS; ++k)
        {
          checks.check(Gv[k - 1] < Gv[k], "Gv points must be strictly increasing");
          checks.check(Pgv[k - 1] <= Pgv[k], "Pgv points must be nondecreasing");
        }
        checks.check(Gv.front() <= Gmin, "Gmin must be at or above the first Gv point");
        checks.check(Gmax <= Gv.back(), "Gmax must be at or below the last Gv point");
      }

      /**
       * @brief Power of the gain curve at a gate position.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] gate Gate position.
       * @return The power.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Hygov<RealT>::gatePower(T gate) const
      {
        return Pgv[0]
               + Math::linseg(gate, Gv[0], Gv[1], Pgv[1] - Pgv[0])
               + Math::linseg(gate, Gv[1], Gv[2], Pgv[2] - Pgv[1])
               + Math::linseg(gate, Gv[2], Gv[3], Pgv[3] - Pgv[2])
               + Math::linseg(gate, Gv[3], Gv[4], Pgv[4] - Pgv[3])
               + Math::linseg(gate, Gv[4], Gv[5], Pgv[5] - Pgv[4]);
      }

      /**
       * @brief Residuals of the governor, of the gate, of the penstock and of the mechanical power.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in HygovInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in HygovInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Hygov<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T yomega = y[XN] + leadlag_gain * (y[OMEGADB] - y[XN]);

        f[XN]      = -yp[XN] + (y[OMEGADB] - y[XN]) / Tnp;
        f[XF]      = -yp[XF] + (y[EF] - y[XF]) / Tf;
        f[C]       = -yp[C] + Math::antiwindup(y[C], y[RC], Gmin, Gmax);
        f[G]       = -yp[G] + (y[C] - y[G]) / Tg;
        f[Q]       = -yp[Q] + (Hdam - y[H]) / Tw;
        f[OMEGADB] = -y[OMEGADB] + Math::deadband1(u[OMEGA], -db1, db1);
        f[EF]      = -y[EF] + (u[PREF] + u[PAUX]) - yomega - Rperm * y[C];
        f[FC]      = -Rtemp * y[FC] + y[XF] / Tr + (y[EF] - y[XF]) / Tf;
        f[RC]      = -y[RC] + Math::clamp(y[FC], -Velm, Velm);
        f[PGV]     = -y[PGV] + gatePower(y[G]);
        f[H]       = -y[Q] * y[Q] + y[H] * y[PGV] * y[PGV];
        f[PMECH]   = -y[PMECH] + At * y[H] * (y[Q] - Qnl) - Dturb * u[OMEGA] * y[G];
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

/**
 * @file IeeestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE power system stabilizer.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Stabilizer/IEEEST`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Ieeest/Ieeest.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Set the notch-filter coefficients and the selections of the blocks.
       */
      template <typename RealT>
      void Ieeest<RealT>::setDerivedParameters()
      {
        a1 = A1 + A3;
        a2 = A2 + A4 + A1 * A3;
        a3 = A1 * A4 + A2 * A3;
        a4 = A2 * A4;

        // The residual has no branches, so the order of the notch filter and each bypass are selections
        const bool fourth = std::abs(a4) > ZERO<RealT>;
        const bool third  = !fourth && std::abs(a3) > ZERO<RealT>;
        const bool second = !fourth && !third && std::abs(a2) > ZERO<RealT>;
        use_4th_order     = static_cast<RealT>(fourth);
        use_3rd_order     = static_cast<RealT>(third);
        use_2nd_order     = static_cast<RealT>(second);
        use_notch         = use_4th_order + use_3rd_order + use_2nd_order;
        inv_a4            = use_4th_order / (a4 + (ONE<RealT> - use_4th_order));
        inv_a3            = use_3rd_order / (a3 + (ONE<RealT> - use_3rd_order));
        inv_a2            = use_2nd_order / (a2 + (ONE<RealT> - use_2nd_order));
        use_T2            = static_cast<RealT>(std::abs(T2) > ZERO<RealT>);
        use_T4            = static_cast<RealT>(std::abs(T4) > ZERO<RealT>);
        use_T6            = static_cast<RealT>(std::abs(T6) > ZERO<RealT>);
      }

      /**
       * @brief Check the order of the notch filter and the parameters that are not supported.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Ieeest<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(use_notch > ZERO<RealT> || std::abs(a1) <= ZERO<RealT>, "a first-order notch filter is not supported");
        checks.check(Lsmin <= Lsmax, "Lsmin must be less than or equal to Lsmax");
        checks.check(std::abs(Vcl) <= ZERO<RealT> && std::abs(Vcu) <= ZERO<RealT>, "Vcl and Vcu must be zero: not supported");
        checks.check(std::abs(Tdelay) <= ZERO<RealT>, "Tdelay must be zero: not supported");
      }

      /**
       * @brief Residuals of the notch filter, of the lead-lag blocks, of the washout and of the limited signal.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in IeeestInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in IeeestInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Ieeest<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T input  = u[U];
        const T x2_rhs = (use_4th_order + use_3rd_order) * y[X3]
                         + use_2nd_order * (-y[X1] - a1 * y[X2] + input) * inv_a2;

        f[X1] = -yp[X1] + use_notch * y[X2];
        f[X2] = -yp[X2] + x2_rhs;
        f[X3] = -yp[X3] + use_4th_order * y[X4]
                + use_3rd_order * (-y[X1] - a1 * y[X2] - a2 * y[X3] + input) * inv_a3;
        f[X4]  = -yp[X4] + use_4th_order * (-y[X1] - a1 * y[X2] - a2 * y[X3] - a3 * y[X4] + input) * inv_a4;
        f[X5]  = -T2 * yp[X5] - y[X5] + y[V4];
        f[X6]  = -T4 * yp[X6] - y[X6] + y[V5];
        f[X7]  = -T6 * yp[X7] - y[X7] + y[V6];
        f[V4]  = -y[V4] + (ONE<RealT> - use_notch) * input + use_notch * (y[X1] + A5 * y[X2] + A6 * x2_rhs);
        f[V5]  = use_T2 * (-T2 * (y[V5] - y[X5]) + T1 * (y[V4] - y[X5])) + (ONE<RealT> - use_T2) * (y[V4] - y[V5]);
        f[V6]  = use_T4 * (-T4 * (y[V6] - y[X6]) + T3 * (y[V5] - y[X6])) + (ONE<RealT> - use_T4) * (y[V5] - y[V6]);
        f[V7]  = use_T6 * (-T6 * y[V7] + Ks * T5 * (y[V6] - y[X7])) + (ONE<RealT> - use_T6) * (Ks * y[V6] - y[V7]);
        f[VSS] = -y[VSS] + Math::clamp(y[V7], Lsmin, Lsmax);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

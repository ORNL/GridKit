/**
 * @file Esst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an IEEE type ST4B excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESST4B`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Esst4b/Esst4b.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      /**
       * @brief Raise the lags to their floor and resolve the potential source gain.
       */
      template <typename RealT>
      void Esst4b<RealT>::setDerivedParameters()
      {
        Tr = std::max(Tr, TIME_CONSTANT_MINIMUM);
        Ta = std::max(Ta, TIME_CONSTANT_MINIMUM);

        const RealT angle = ThetaP * RADIANS_PER_DEGREE;
        kp_r              = Kp * std::cos(angle);
        kp_i              = Kp * std::sin(angle);
      }

      /**
       * @brief Check the gains and the limits.
       *
       * @param[in,out] checks Receives the failed checks.
       *
       * @pre `setDerivedParameters` has set the derived members.
       */
      template <typename RealT>
      void Esst4b<RealT>::verify(ConfigurationChecks& checks) const
      {
        checks.check(Kpr >= ZERO<RealT> && Kir >= ZERO<RealT>, "Kpr and Kir must be nonnegative");
        checks.check(Kpm >= ZERO<RealT> && Kim >= ZERO<RealT>, "Kpm and Kim must be nonnegative");
        checks.check(Vrmin <= Vrmax, "Vrmin must be less than or equal to Vrmax");
        checks.check(Vmmin <= Vmmax, "Vmmin must be less than or equal to Vmmax");
        checks.check(Kc >= ZERO<RealT>, "Kc must be nonnegative");
        checks.check(Vbmax > ZERO<RealT>, "Vbmax must be positive");
        checks.check(Vgmax >= ZERO<RealT>, "Vgmax must be nonnegative");
      }

      /**
       * @brief Square root, which has no derivative at zero and below.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] x Argument.
       * @return Its square root, or zero.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Esst4b<RealT>::root(T x)
      {
        // The product keeps the dependency on `x`
        T value = ZERO<RealT> * x;
        if (x > ZERO<RealT>)
        {
          value = std::sqrt(x);
        }
        return value;
      }

      /**
       * @brief Source voltage after the rectifier regulation.
       *
       * The magnitude of the potential and current source, times the
       * regulation at the loading current, on its three ranges without
       * dividing by the magnitude.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] vr Real part of the terminal voltage.
       * @param[in] vi Imaginary part of the terminal voltage.
       * @param[in] ir Real part of the terminal current.
       * @param[in] ii Imaginary part of the terminal current.
       * @param[in] ifd Field current on the exciter base.
       * @return The source voltage.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] T Esst4b<RealT>::sourceVoltage(T vr, T vi, T ir, T ii, T ifd) const
      {
        const RealT sqrt3 = std::numbers::sqrt3_v<RealT>;
        const RealT kv    = Ki + Xl * kp_r;

        const T er = kp_r * vr - kp_i * vi - Xl * kp_i * ir - kv * ii;
        const T ei = kp_i * vr + kp_r * vi + kv * ir - Xl * kp_i * ii;
        const T ve = root(er * er + ei * ei);

        const T load   = Kc * ifd;
        const T first  = Math::min(load, ARC_START * ve);
        const T middle = Math::clamp(load, ARC_START * ve, ARC_END * ve);
        const T last   = Math::clamp(load, ARC_END * ve, ve);
        const T arc    = root(ARC_END * ve * ve - middle * middle);

        return ve - first / sqrt3 + (arc - ARC_END * ve) - sqrt3 * (last - ARC_END * ve);
      }

      /**
       * @brief Residuals of the voltage sensing, of the voltage and field regulators, of the source and of the field voltage.
       *
       * @tparam T Scalar type of the kernel.
       * @param[in] y Internal variables, in Esst4bInternalVariables order.
       * @param[in] yp Their time derivatives.
       * @param[in] u Inputs, in Esst4bInputs order.
       * @param[out] f One residual for each internal variable.
       */
      template <typename RealT>
      template <typename T>
      [[gnu::always_inline]] void Esst4b<RealT>::internalResidual(const T* y, const T* yp, const T* u, T* f) const
      {
        const T ev = u[VREF] + u[VS] + u[VUEL] - y[VC];
        const T vr = Kpr * ev + y[XR];
        const T em = y[VA] - Math::min(Kg * y[EFD], Vgmax);
        const T vm = Kpm * em + y[XM];

        f[VC]  = -yp[VC] + (u[VT] - y[VC]) / Tr;
        f[XR]  = -yp[XR] + Math::antiwindup(vr, Kir * ev, Vrmin, Vrmax);
        f[VA]  = -yp[VA] + (Math::clamp(vr, Vrmin, Vrmax) - y[VA]) / Ta;
        f[XM]  = -yp[XM] + Math::antiwindup(vm, Kim * em, Vmmin, Vmmax);
        f[VB]  = -y[VB] + Math::min(sourceVoltage(u[VR], u[VI], u[IR], u[II], u[IFD]), Vbmax);
        f[EFD] = -y[EFD] + y[VB] * Math::min(Math::clamp(vm, Vmmin, Vmmax), u[VOEL]);
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

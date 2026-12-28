/**
 * @file Esst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST4B exciter model.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/Controller/Constants.hpp>
#include <GridKit/Model/Controller/Esst4b/Esst4b.hpp>
#include <GridKit/Model/Controller/Initialization.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Model
  {
    namespace Controller
    {
      template <typename real_type>
      template <ParameterData data_type>
      Esst4b<real_type>::Esst4b(const data_type& data)
      {
        using ParameterT = Esst4bParameters;

        const ParameterReader reader(data, "Esst4b");

        mva_    = reader.readReal(ParameterT::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(ParameterT::Tr).value_or(Tr_);
        Kpr_    = reader.readReal(ParameterT::Kpr).value_or(Kpr_);
        Kir_    = reader.readReal(ParameterT::Kir).value_or(Kir_);
        Vrmax_  = reader.readReal(ParameterT::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(ParameterT::Vrmin).value_or(Vrmin_);
        Ta_     = reader.readNonNegative(ParameterT::Ta).value_or(Ta_);
        Kpm_    = reader.readReal(ParameterT::Kpm).value_or(Kpm_);
        Kim_    = reader.readReal(ParameterT::Kim).value_or(Kim_);
        Vmmax_  = reader.readReal(ParameterT::Vmmax).value_or(Vmmax_);
        Vmmin_  = reader.readReal(ParameterT::Vmmin).value_or(Vmmin_);
        Kg_     = reader.readReal(ParameterT::Kg).value_or(Kg_);
        Kp_     = reader.readReal(ParameterT::Kp).value_or(Kp_);
        Ki_     = reader.readReal(ParameterT::Ki).value_or(Ki_);
        Vbmax_  = reader.readReal(ParameterT::Vbmax).value_or(Vbmax_);
        Kc_     = reader.readReal(ParameterT::Kc).value_or(Kc_);
        Xl_     = reader.readReal(ParameterT::Xl).value_or(Xl_);
        ThetaP_ = reader.readReal(ParameterT::ThetaP).value_or(ThetaP_);
        Vgmax_  = reader.readReal(ParameterT::Vgmax).value_or(Vgmax_);

        setDerivedParameters();
      }

      template <typename real_type>
      void Esst4b<real_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM<RealT> || Ta_ < TIME_CONSTANT_MINIMUM<RealT>)
        {
          static std::atomic<bool> warned{false};
          if (!warned.exchange(true))
          {
            Utilities::Logger::warning() << "Esst4b: Tr and Ta below " << TIME_CONSTANT_MINIMUM<RealT>
                                         << " s are raised to that floor\n";
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM<RealT>);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM<RealT>);

        kp_r_ = Kp_ * std::cos(ThetaP_ * RADIANS_PER_DEGREE);
        kp_i_ = Kp_ * std::sin(ThetaP_ * RADIANS_PER_DEGREE);
      }

      template <typename real_type>
      ConfigurationChecks Esst4b<real_type>::verify() const
      {
        ConfigurationChecks checks("Esst4b");
        checks.check(mva_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ >= ZERO<RealT> && Kir_ >= ZERO<RealT>, "Kpr and Kir must be non-negative");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Kpm_ >= ZERO<RealT> && Kim_ >= ZERO<RealT>, "Kpm and Kim must be non-negative");
        checks.check(Kpm_ > ZERO<RealT> || Kim_ > ZERO<RealT>, "Kpm and Kim must not both be zero");
        checks.check(Vmmin_ <= Vmmax_, "Vmmin must be less than or equal to Vmmax");
        checks.check(Vbmax_ > ZERO<RealT>, "Vbmax must be positive");
        checks.check(Kg_ >= ZERO<RealT> && Kc_ >= ZERO<RealT> && Vgmax_ >= ZERO<RealT>, "Kg, Kc and Vgmax must be non-negative");
        return checks;
      }

      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Esst4b<real_type>::sourceVoltage(value_type ec, value_type p, value_type q) const
      {
        const RealT      kv      = Ki_ + Xl_ * kp_r_;
        const value_type v       = Math::max(ec, V_MINIMUM);
        const value_type er      = kp_r_ * ec + (kv * q - Xl_ * kp_i_ * p) / v;
        const value_type ei      = kp_i_ * ec + (kv * p + Xl_ * kp_i_ * q) / v;
        const value_type squared = er * er + ei * ei;

        // The square roots have no derivative without a source, where the products keep the dependency
        value_type source = ZERO<RealT> * squared;
        if (squared > ZERO<RealT>)
        {
          source = std::sqrt(squared);
        }
        return source;
      }

      /// Rectifier regulation on the two lines and the arc between them.
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline value_type Esst4b<real_type>::rectifierVoltage(value_type ve, value_type ifd) const
      {
        const value_type load        = Kc_ * ifd;
        const value_type first       = Math::min(load, ARC_START * ve);
        const value_type middle      = Math::max(ARC_START * ve, Math::min(load, ARC_END * ve));
        const value_type last        = Math::max(ARC_END * ve, Math::min(load, ve));
        const value_type arc_squared = ARC_END * ve * ve - middle * middle;

        value_type arc = ZERO<RealT> * arc_squared;
        if (arc_squared > ZERO<RealT>)
        {
          arc = std::sqrt(arc_squared);
        }

        const value_type regulated = ve - first / std::numbers::sqrt3_v<RealT> + arc - ARC_END * ve - std::numbers::sqrt3_v<RealT> * (last - ARC_END * ve);
        return Math::min(regulated, Vbmax_);
      }

      /**
       * @brief Initialize Esst4b from the supplied operating point.
       * @param[out] y Internal variables in equation order.
       * @param[in] w Signal inputs in external variable order.
       * @param[in] efd Field voltage on the exciter base.
       * @param[in] va_system_base System power base in VA.
       * @pre The parameters have passed verification.
       * @return 0 on success, negative for an infeasible initial state.
       */
      template <typename real_type>
      int Esst4b<real_type>::initialize(RealT* y, const RealT* w, RealT efd, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * mva_);
        y[VE]             = sourceVoltage(w[EC], scale * w[P], scale * w[Q]);
        y[VB]             = rectifierVoltage(y[VE], w[IFD]);
        if (y[VB] <= ZERO<RealT>)
        {
          Utilities::Logger::error() << "Esst4b: a positive rectifier voltage is required at initialization.\n";
          return -1;
        }

        // Output of the field regulator, before `Vmmin`, `Vmmax` and `voel` limit it
        const RealT vm = inverseClamp(inverseClamp(efd / y[VB], -std::numeric_limits<RealT>::infinity(), w[VOEL]), Vmmin_, Vmmax_);

        y[VC] = w[EC];
        y[VA] = Math::min(Kg_ * efd, Vgmax_);
        if (Kim_ > ZERO<RealT>)
        {
          y[XM] = vm;
        }
        else
        {
          // Without its integral gain the field regulator is only the gain `Kpm`
          y[XM]  = ZERO<RealT>;
          y[VA] += vm / Kpm_;
        }
        y[XR]  = inverseClamp(y[VA], Vrmin_, Vrmax_) - Kpr_ * (w[VREF] + w[VS] + w[VUEL] - w[EC]);
        y[EFD] = efd;

        return 0;
      }

      /**
       * @brief Evaluate the Esst4b equations.
       * @tparam value_type Scalar used to evaluate the residual.
       * @param[in] y Internal variables in equation order.
       * @param[in] yp Time derivatives of the internal variables.
       * @param[in] w Signal inputs in external variable order.
       * @param[out] f Residuals in internal variable order.
       * @param[in] va_system_base System power base in VA.
       * @return 0 on success.
       */
      template <typename real_type>
      template <typename value_type>
      [[gnu::always_inline]] inline int Esst4b<real_type>::evaluateInternalResidual(
          const value_type* y, const value_type* yp, const value_type* w, value_type* f, RealT va_system_base) const
      {
        const RealT scale = va_system_base / (MEGA<RealT> * mva_);

        const value_type vc   = y[VC];
        const value_type xr   = y[XR];
        const value_type va   = y[VA];
        const value_type xm   = y[XM];
        const value_type ve   = y[VE];
        const value_type vb   = y[VB];
        const value_type efd  = y[EFD];
        const value_type ec   = w[EC];
        const value_type p    = scale * w[P];
        const value_type q    = scale * w[Q];
        const value_type vref = w[VREF];
        const value_type vs   = w[VS];
        const value_type vuel = w[VUEL];
        const value_type voel = w[VOEL];

        const value_type ev = vref + vs + vuel - vc;
        const value_type vr = Kpr_ * ev + xr;
        const value_type em = va - Math::min(Kg_ * efd, Vgmax_);
        const value_type vm = Kpm_ * em + xm;

        f[VC]  = -yp[VC] + (ec - vc) / Tr_;
        f[XR]  = -yp[XR] + Math::antiwindup(vr, Kir_ * ev, Vrmin_, Vrmax_);
        f[VA]  = -yp[VA] + (Math::clamp(vr, Vrmin_, Vrmax_) - va) / Ta_;
        f[XM]  = -yp[XM] + Math::antiwindup(vm, Kim_ * em, Vmmin_, Vmmax_);
        f[VE]  = -ve + sourceVoltage(ec, p, q);
        f[VB]  = -vb + rectifierVoltage(ve, w[IFD]);
        f[EFD] = -efd + vb * Math::min(Math::clamp(vm, Vmmin_, Vmmax_), voel);

        return 0;
      }
    } // namespace Controller
  } // namespace Model
} // namespace GridKit

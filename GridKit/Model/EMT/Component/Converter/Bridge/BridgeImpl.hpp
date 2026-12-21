/**
 * @file BridgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT converter bridge.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Bridge<scalar_type, index_type>::Bridge(const ModelDataT& data)
      : ComponentT(std::type_identity<Bridge>{}),
        N_(data.N),
        Rs_(data.Rs),
        Ls_(data.Ls),
        C_(data.C),
        Rd_(data.Rd),
        Rg_(data.Rg),
        Lg_(data.Lg),
        pwm_(data.pwm)
    {
      for (size_t n = 0; n < LEGS; ++n)
      {
        gamma_[n] = -TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(n) / THREE<RealT>;
      }

      if (!data.initial_values.empty())
      {
        using Values = typename ModelDataT::InitialValues;
        i_           = requireInitialValue(data, Values::i, LEGS);
        vo_          = requireInitialValue(data, Values::vo, LEGS);
        ig_          = requireInitialValue(data, Values::ig, LEGS);
        theta_       = requireInitialScalar(data, Values::theta);
        mdq_         = requireInitialValue(data, Values::mdq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::initialize()
    {
      const auto* pos = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::vpos));
      const auto* neg = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::vneg));
      if (!pos || !neg || pos->voltage().omega != 0 || neg->voltage().omega != 0 || mdq_.omega != 0 || mdq_.values.size() != 2)
      {
        return 1;
      }
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) || vo_.initialize(this->y(InternalVariablesT::vo), this->yp(InternalVariablesT::vo)) || ig_.initialize(this->y(InternalVariablesT::ig), this->yp(InternalVariablesT::ig)))
      {
        return 1;
      }
      auto*                   y   = this->y_.getData();
      auto*                   yp  = this->yp_.getData();
      const RealT             m[] = {mdq_.values[0].real(), mdq_.values[1].real()};
      std::array<RealT, LEGS> abc;
      modulation(theta_, m, abc.data());
      pwm_.switching(abc.data(), this->time(), y + S);
      const auto current = park(y + I, theta_);
      const auto voltage = park(y + VO, theta_);
      y[ID]              = current.d;
      y[IQ]              = current.q;
      y[VOD]             = voltage.d;
      y[VOQ]             = voltage.q;

      // A switching pole voltage sets the instantaneous inductor slope.
      const RealT vp = pos->voltage().values[0].real();
      const RealT vn = neg->voltage().values[0].real();
      for (IdxT k = 0; k < LEGS; ++k)
      {
        const RealT vf = y[VO + k] + Rd_ * (y[I + k] - y[IG + k]);
        yp[I + k]      = (vn + y[S + k] * (vp - vn) - vf - Rs_ * y[I + k]) / Ls_;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      const auto* y = this->y_.getData();
      for (const auto& [offset, value] : {std::pair{I, &i_}, std::pair{VO, &vo_}, std::pair{IG, &ig_}})
      {
        for (IdxT k = 0; k < LEGS; ++k)
        {
          auto& row = state[this->variable_indices_[offset + k]];
          row.value = value->values[k];
          row.omega = value->omega;
          row.scale = std::abs(offset == VO ? i_.values[k] : vo_.values[k]);
        }
      }
      for (IdxT k = S; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = y[k];
        row.scale = std::abs(y[k]);
      }
      std::array<RealT, LEGS + 2> injection{};
      externalResidual<RealT>(y, nullptr, nullptr, nullptr, injection.data());
      for (IdxT k = 0; k < LEGS; ++k)
      {
        state[this->residual_indices_[this->size() + BUS + k]].addCurrent(ig_.values[k], ig_.omega);
      }
      for (auto terminal : {VPOS, VNEG})
      {
        state[this->residual_indices_[this->size() + terminal]].addCurrent(injection[terminal], ZERO<RealT>);
      }
      return this->initializeInput(state, InputsT::theta, {0, {theta_}}) || this->initializeInput(state, InputsT::mdq, mdq_);
    }

    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      return this->checkInput(state, InputsT::theta, {0, {theta_}}) || this->checkInput(state, InputsT::mdq, mdq_);
    }

    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill_n(this->tag_.begin(), S, true);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bridge<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bridge");
      checks.check(N_ == LEGS, "N must be 3");
      checks.check(Rs_ >= ZERO<RealT> && Rg_ >= ZERO<RealT>, "Rs and Rg must be nonnegative");
      checks.check(Ls_ > ZERO<RealT> && Lg_ > ZERO<RealT>, "Ls and Lg must be positive");
      checks.check(Rd_ >= ZERO<RealT>, "Rd must be nonnegative");
      checks.check(C_ > ZERO<RealT>, "C must be positive");
      const Model::ConfigurationChecks pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Set the voltage tolerances to the bus tolerance, and the current
     *        tolerances to `rel_tol` times the system power base over the
     *        bus base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus at terminal `bus` has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_tol  = this->externalTolerance(BUS);
      const RealT v_base = v_tol / rel_tol;
      const RealT i_tol  = rel_tol * this->va_system_base_ / v_base;

      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::i), i_tol);
      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::vo), v_tol);
      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::ig), i_tol);
      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::s), rel_tol);
      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::idq), i_tol);
      std::ranges::fill(this->absoluteTolerance(BridgeInternalVariables::vodq), v_tol);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void Bridge<scalar_type, index_type>::modulation(T theta, const T* mdq, T* m) const
    {
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        const T angle = theta + gamma_[n];
        m[n]          = mdq[0] * std::cos(angle) - mdq[1] * std::sin(angle);
      }
    }

    template <typename scalar_type, typename index_type>
    template <typename EvaluateT>
    int Bridge<scalar_type, index_type>::evaluate(EvaluateT evaluate) const
    {
      switch (pwm_.series())
      {
      case PwmSeries::pulses:
        return evaluate(Kernels<PwmSeries::pulses>{*this});
      case PwmSeries::harmonics:
        return evaluate(Kernels<PwmSeries::harmonics>{*this});
      case PwmSeries::duty:
        break;
      }
      return evaluate(Kernels<PwmSeries::duty>{*this});
    }

    template <typename scalar_type, typename index_type>
    template <PwmSeries series, typename T>
    [[gnu::always_inline]] void
    Bridge<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      std::array<T, LEGS> m, s;
      modulation(w[THETA], w + MD, m.data());
      pwm_.template switching<series>(m.data(), this->time(), s.data());
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        const T e  = w[VNEG] + y[S + n] * (w[VPOS] - w[VNEG]);
        const T vf = y[VO + n] + Rd_ * (y[I + n] - y[IG + n]);
        f[I + n]   = Ls_ * yp[I + n] + Rs_ * y[I + n] + vf - e;
        f[VO + n]  = C_ * yp[VO + n] + y[IG + n] - y[I + n];
        f[IG + n]  = Lg_ * yp[IG + n] + Rg_ * y[IG + n] + w[BUS + n] - vf;
        f[S + n]   = s[n] - y[S + n];
      }
      const auto current = park(y + I, w[THETA]);
      const auto voltage = park(y + VO, w[THETA]);
      f[ID]              = current.d - y[ID];
      f[IQ]              = current.q - y[IQ];
      f[VOD]             = voltage.d - y[VOD];
      f[VOQ]             = voltage.q - y[VOQ];
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Bridge<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      T ip = ZERO<RealT>;
      T in = ZERO<RealT>;
#pragma clang loop unroll(full)
      for (size_t n = 0; n < LEGS; ++n)
      {
        f[BUS + n]  = y[IG + n];
        ip         -= y[S + n] * y[I + n];
        in         -= (ONE<RealT> - y[S + n]) * y[I + n];
      }
      f[VPOS] = ip;
      f[VNEG] = in;
    }
  } // namespace EMT
} // namespace GridKit

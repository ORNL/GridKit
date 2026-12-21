/**
 * @file DcDcImpl.hpp
 * @brief Definition of the bidirectional DC-DC converter.
 */

#pragma once

#include <cmath>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    DcDc<scalar_type, index_type>::DcDc(const ModelDataT& data)
      : ComponentT(std::type_identity<DcDc>{}),
        R_(data.R),
        L_(data.L),
        pwm_(data.pwm)
    {
      if (!data.initial_values.empty())
      {
        i_    = requireInitialScalar(data, DcDcInitialValues::i);
        duty_ = requireInitialScalar(data, DcDcInitialValues::duty);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks DcDc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("DcDc");
      checks.check(std::isfinite(R_) && R_ >= ZERO<RealT>, "R must be finite and nonnegative");
      checks.check(std::isfinite(L_) && L_ > ZERO<RealT>, "L must be finite and positive");
      checks.check(duty_ >= ZERO<RealT> && duty_ <= ONE<RealT>, "duty must be between 0 and 1");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::initialize()
    {
      std::array<RealT, NUM_BUS_VARIABLES.size()> v;
      for (auto terminal : Utilities::enum_values<BusesT>())
      {
        const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(terminal));
        if (!bus || bus->voltage().omega != ZERO<RealT>)
        {
          return 1;
        }
        v[static_cast<IdxT>(terminal)] = bus->voltage().values[0].real();
      }
      const RealT m = TWO<RealT> * duty_ - ONE<RealT>;
      auto*       y = this->y_.getData();
      y[I]          = i_;
      pwm_.switching(&m, this->time(), y + S);
      this->yp_.getData()[I] = (v[VLOW] - v[VNEG] - y[S] * (v[VPOS] - v[VNEG]) - R_ * i_) / L_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      const auto* y                           = this->y_.getData();
      auto&       current                     = state[this->variable_indices_[I]];
      current.value                           = i_;
      current.scale                           = std::abs(L_ * this->yp_.getData()[I]) + std::abs(R_ * i_);
      state[this->variable_indices_[S]].value = y[S];
      std::array<RealT, NUM_BUS_VARIABLES.size()> injection;
      externalResidual<RealT>(y, nullptr, nullptr, nullptr, injection.data());
      for (IdxT k = 0; k < injection.size(); ++k)
      {
        state[this->residual_indices_[this->size() + k]].addCurrent(injection[k], ZERO<RealT>);
      }
      return this->initializeInput(state, InputsT::duty, {0, {duty_}});
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      return this->checkInput(state, InputsT::duty, {0, {duty_}});
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[I] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base                                = this->externalTolerance(VLOW) / rel_tol;
      this->absoluteTolerance(InternalVariablesT::i)[0] = rel_tol * this->va_system_base_ / v_base;
      this->absoluteTolerance(InternalVariablesT::s)[0] = rel_tol;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <PwmSeries series, typename T>
    [[gnu::always_inline]] void DcDc<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const T m = TWO<RealT> * w[DUTY] - ONE<RealT>;
      T       s;
      pwm_.template switching<series>(&m, this->time(), &s);
      f[I] = L_ * yp[I] + R_ * y[I] + w[VNEG] + y[S] * (w[VPOS] - w[VNEG]) - w[VLOW];
      f[S] = s - y[S];
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void DcDc<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = y[S] * y[I];
      f[VNEG] = (ONE<RealT> - y[S]) * y[I];
      f[VLOW] = -y[I];
    }
  } // namespace EMT
} // namespace GridKit

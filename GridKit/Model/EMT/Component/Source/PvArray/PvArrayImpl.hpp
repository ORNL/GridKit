/**
 * @file PvArrayImpl.hpp
 * @brief Definition of the five-point photovoltaic array.
 */

#pragma once

#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    PvArray<scalar_type, index_type>::PvArray(const ModelDataT& data)
      : ComponentT(std::type_identity<PvArray>{}),
        voltage_(data.V),
        current_(data.I)
    {
      if (!data.initial_values.empty())
      {
        irradiance_ = requireInitialScalar(data, PvArrayInitialValues::irradiance);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks PvArray<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("PvArray");
      checks.check(std::isfinite(irradiance_) && irradiance_ >= ZERO<RealT>, "Irradiance must be finite and nonnegative");
      if (voltage_.size() != 5 || current_.size() != 5)
      {
        checks.fail("V and I must each contain five values");
        return checks;
      }
      checks.check(voltage_.front() == ZERO<RealT> && current_.back() == ZERO<RealT> && current_.front() > ZERO<RealT>, "Curve must run from short circuit to open circuit");
      for (size_t k = 1; k < voltage_.size(); ++k)
      {
        checks.check(std::isfinite(voltage_[k]) && voltage_[k] > voltage_[k - 1], "V must be finite and strictly increasing");
        checks.check(std::isfinite(current_[k - 1]) && current_[k] <= current_[k - 1], "I must be finite and nonincreasing");
      }
      return checks;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] T PvArray<scalar_type, index_type>::current(T voltage) const
    {
      const RealT scale = voltage_.back();
      RealT       slope = (current_[1] - current_[0]) / (voltage_[1] - voltage_[0]);
      T           i     = current_[0] + slope * voltage;
      for (size_t k = 1; k < 4; ++k)
      {
        const RealT next  = (current_[k + 1] - current_[k]) / (voltage_[k + 1] - voltage_[k]);
        i                += (next - slope) * scale * Math::ramp((voltage - voltage_[k]) / scale);
        slope             = next;
      }
      return i;
    }

    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::initialize()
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
      this->y_.getData()[I] = irradiance_ * current(v[VPOS] - v[VNEG]);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      const RealT i                           = this->y_.getData()[I];
      state[this->variable_indices_[I]].value = i;
      state[this->residual_indices_[this->size() + VPOS]].addCurrent(i, ZERO<RealT>);
      state[this->residual_indices_[this->size() + VNEG]].addCurrent(-i, ZERO<RealT>);
      return this->initializeInput(state, InputsT::irradiance, {0, {irradiance_}});
    }

    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      return this->checkInput(state, InputsT::irradiance, {0, {irradiance_}});
    }

    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      this->absoluteTolerance(InternalVariablesT::i)[0] = rel_tol * current_.front();
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void PvArray<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      f[I] = w[IRRADIANCE] * current(w[VPOS] - w[VNEG]) - y[I];
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void PvArray<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = y[I];
      f[VNEG] = -y[I];
    }
  } // namespace EMT
} // namespace GridKit

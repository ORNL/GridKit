/**
 * @file VariableCapacitor.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT test model with a bus port, a signal input and a signal output.
 */

#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <map>
#include <string_view>
#include <tuple>

#include <GridKit/Model/EMT/ComponentDependencyTracking.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class VariableCapacitorParameters : size_t
    {
      N, ///< Number of phases
    };

    enum class VariableCapacitorBuses : size_t
    {
      bus,
    };

    enum class VariableCapacitorSignalInputs : size_t
    {
      u, ///< Command for the square root of the capacitance of each phase
    };

    enum class VariableCapacitorSignalOutputs : size_t
    {
      c, ///< Capacitance of each phase
    };

    enum class VariableCapacitorMonitorableVariables : size_t
    {
      c, ///< Capacitance of each phase
      i, ///< Current injected into each bus phase
    };

    enum class VariableCapacitorInternalVariables : size_t
    {
      c, ///< Capacitance of each phase [F]
      w, ///< Filtered command
    };

    enum class VariableCapacitorInitialValues : size_t
    {
      u, ///< Command for the square root of the capacitance
      c, ///< Capacitance
    };

    template <typename RealT, typename IdxT>
    struct VariableCapacitorData
    {
      using Parameters    = VariableCapacitorParameters;
      using InitialValues = VariableCapacitorInitialValues;

      IdxT N{0};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::u, N);
        requireInitialValue(values, InitialValues::c, N);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::N, &VariableCapacitorData::N}};
    };

    /// Capacitor with `dw/dt = u - w` and `c = w^2`, which injects `-c dv/dt` into each phase
    template <typename scalar_type, typename index_type>
    class VariableCapacitor final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = VariableCapacitorData<RealT, IdxT>;
      using InternalVariablesT    = VariableCapacitorInternalVariables;
      using BusesT                = VariableCapacitorBuses;
      using SignalInputsT         = VariableCapacitorSignalInputs;
      using SignalOutputsT        = VariableCapacitorSignalOutputs;
      using MonitorableVariablesT = VariableCapacitorMonitorableVariables;

      static constexpr std::string_view CLASS_NAME = "VariableCapacitor";

      static constexpr std::array SIGNAL_OUTPUTS{InternalVariablesT::c};

      static constexpr InitialDerivative initialDerivative(SignalOutputsT)
      {
        return InitialDerivative::model;
      }

      explicit VariableCapacitor(const ModelDataT& data)
        : num_phases_(data.N)
      {
        this->setLayout({num_phases_, num_phases_}, {num_phases_}, {num_phases_});
        this->setMonitor(MonitorableVariablesT::c, InternalVariablesT::c);
        this->setMonitor(MonitorableVariablesT::i, num_phases_, [this](IdxT phase)
                         { return current(phase, this->y_.getData(), this->connectedBus(BusesT::bus).yp().getData()); });
        if (!data.initial_values.empty())
        {
          u_ = requireInitialValue(data, ModelDataT::InitialValues::u, num_phases_);
          c_ = requireInitialValue(data, ModelDataT::InitialValues::c, num_phases_);
        }
      }

      Model::ConfigurationChecks verify() const override
      {
        return Model::ConfigurationChecks("VariableCapacitor");
      }

      int initialize() override
      {
        auto w = u_;
        for (auto& value : w.values)
        {
          value /= std::complex<RealT>{ONE<RealT>, u_.omega};
        }
        const auto y  = this->y(InternalVariablesT::w);
        const auto wp = this->yp(InternalVariablesT::w);
        const auto cp = this->yp(InternalVariablesT::c);
        if (w.initialize(y, wp) != 0 || c_.initialize(this->y(InternalVariablesT::c), cp) != 0)
        {
          return 1;
        }
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          cp[phase] = TWO<RealT> * y[phase] * wp[phase];
        }
        return 0;
      }

      int tagDifferentiable() override
      {
        this->external_tag_.assign(num_phases_, true);
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          this->tag_[num_phases_ + phase] = true;
        }
        return 0;
      }

      int allocate() override
      {
        return ComponentT::allocate(*this);
      }

      int evaluateResidual() override
      {
        return ComponentT::evaluateResidual(*this);
      }

      int evaluateJacobian() override
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
      {
        const T* u = w + this->inputOffset(SignalInputsT::u);
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          const IdxT index = num_phases_ + phase;
          f[phase]         = -y[phase] + y[index] * y[index];
          f[index]         = -yp[index] - y[index] + u[phase];
        }
      }

      template <typename T>
      void externalResidual(const T* y, const T*, const T*, const T* wp, T* f) const
      {
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          f[phase] = current(phase, y, wp);
        }
      }

    private:
      /// Current injected into bus phase `phase`
      template <typename T>
      static T current(IdxT phase, const T* y, const T* wp)
      {
        return -y[phase] * wp[phase];
      }

      InitialValue<RealT> u_;
      InitialValue<RealT> c_;

      IdxT num_phases_{0};
    };
  } // namespace EMT
} // namespace GridKit

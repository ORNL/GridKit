/**
 * @file SwitchImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT ideal switch.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <stdexcept>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Switch/Switch.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Each phase has one current, two terminal voltages and an opening command.
    template <typename scalar_type, typename index_type>
    Switch<scalar_type, index_type>::Switch(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);

      this->size_   = num_phases_;
      v2_offset_    = num_phases_;
      open_offset_  = v2_offset_ + num_phases_;
      this->w_size_ = open_offset_ + num_phases_;
      i2_offset_    = num_phases_;
      this->h_size_ = i2_offset_ + num_phases_;

      this->buses_[SwitchBuses::bus1]         = {.voltage = v1_offset_, .current = i1_offset_};
      this->buses_[SwitchBuses::bus2]         = {.voltage = v2_offset_, .current = i2_offset_};
      this->inputs_[SwitchSignalInputs::open] = {open_offset_, num_phases_, i12_offset_};

      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Switch<scalar_type, index_type>::~Switch() = default;

    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameter = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "Switch");

      num_phases_ = reader.readInteger(Parameter::num_phases).value_or(num_phases_);
    }

    /// The operating point supplies the current and position of each contact.
    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::setInitialValues(const DeviceState<RealT>& state)
    {
      using InitialValueT = typename ModelDataT::InitialValues;
      const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);
      i12_  = values.read(InitialValueT::i12).value();
      open_ = values.read(InitialValueT::open).value();
      if (open_.values.size() != num_phases_)
      {
        throw std::invalid_argument("Expected one switch position per phase");
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Switch<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Switch");
      bus_ports_.verify(checks, {num_phases_, num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(!this->getPorts().in[SwitchSignalInputs::open].connected(), "signal input 'open' cannot be connected");
      return checks;
    }

    /// Initialize the series current and whether each phase is open.
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::initialize()
    {
      if (const int status = this->initializeVariables(i12_offset_, num_phases_, i12_))
      {
        return status;
      }
      auto v1 = bus_ports_[SwitchBuses::bus1].initialVoltage();
      auto v2 = bus_ports_[SwitchBuses::bus2].initialVoltage();
      if (v1.values.size() != num_phases_ || v2.values.size() != num_phases_)
      {
        Log::error() << "Switch: missing terminal voltages\n";
        return -1;
      }
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT open = open_.values[phase][0];
        if (open_.omega != ZERO<RealT> || open_.values[phase][1] != ZERO<RealT> || (open != ZERO<RealT> && open != ONE<RealT>) )
        {
          Log::error() << "Switch: 'open' must be the constant 0 or 1 on phase " << phase + 1 << '\n';
          return -1;
        }
        if (open == ONE<RealT>)
        {
          if (magnitude(i12_.values[phase]) > INITIAL_STATE_TOLERANCE<RealT>)
          {
            Log::error() << "Switch: an open phase must carry zero current\n";
            return -1;
          }
          v1.values[phase] = {};
          v2.values[phase] = {};
        }
        w_.getData()[open_offset_ + phase] = open;
      }
      w_.setDataUpdated();
      if (!v1.matches(v2))
      {
        Log::error() << "Switch: voltages on a closed phase must agree\n";
        return -1;
      }
      return 0;
    }

    /// Set the current tolerances to `rel_tol` times the system power base over the base voltage at terminal 1.
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus1 = bus_ports_[SwitchBuses::bus1];
      return abs_tol_.setToConst(rel_tol * this->va_system_base_ / bus1.baseVoltage());
    }

    /**
     * @brief Internal residual
     *
     * The current of an open phase, or the voltage across a closed one.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    int Switch<scalar_type, index_type>::evaluateInternalResidual(
        const T* y, [[maybe_unused]] const T* yp, const T* w, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const T open           = w[open_offset_ + phase];
        f[i12_offset_ + phase] = open * y[i12_offset_ + phase] + (ONE<RealT> - open) * (w[v2_offset_ + phase] - w[v1_offset_ + phase]);
      }
      return 0;
    }

    /// Coupling residual
    template <typename scalar_type, typename index_type>
    template <typename T>
    int Switch<scalar_type, index_type>::evaluateCouplingResidual(
        const T* y, [[maybe_unused]] const T* yp, [[maybe_unused]] const T* w, T* h) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        h[i1_offset_ + phase] = -y[i12_offset_ + phase];
        h[i2_offset_ + phase] = y[i12_offset_ + phase];
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Switch<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Switch<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::i12, num_phases_, [this](IdxT phase)
                    { return y_.getData()[i12_offset_ + phase]; });
    }
  } // namespace EMT
} // namespace GridKit

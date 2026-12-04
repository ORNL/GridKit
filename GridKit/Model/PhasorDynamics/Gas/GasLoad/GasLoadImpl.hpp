/**
 * @file GasLoadImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the gas load model.
 */
#pragma once

#include <cmath>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasLoad/GasLoad.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /**
       * @brief Construct a gas load with no internal variables or equations.
       * @param bus  Gas-bus terminal
       * @param data Turbine heat rate and monitor selections
       */
      template <typename scalar_type, typename index_type>
      GasLoad<scalar_type, index_type>::GasLoad(GasBusT* bus, const ModelDataT& data)
        : bus_(bus),
          monitor_(std::make_unique<MonitorT>(data))
      {
        const Model::ParameterReader parameters(data, "GasLoad");
        H_          = parameters.readReal(GasLoadParameters::H).value_or(ZERO<RealT>);
        k_f_        = H_ / 160.712;
        this->size_ = 0;

        monitor_->set(GasLoadMonitorableVariables::q, [this]
                      { return terminalFlow(ports_.in[GasLoadSignalInputs::pmech].readSignal()); });
      }

      template <typename scalar_type, typename index_type>
      GasLoad<scalar_type, index_type>::~GasLoad() = default;

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        this->gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::allocate()
      {
        this->ws_indices_.assign(1, INVALID_INDEX<IdxT>);
        this->allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GasLoad<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GasLoad");
        checks.check(bus_ != nullptr, "bus terminal is required");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(std::isfinite(this->va_system_base_) && this->va_system_base_ > ZERO<RealT>,
                     "system power base must be finite and positive");
        checks.check(ports_.in[GasLoadSignalInputs::pmech].linked(), "pmech input must have a linked source");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::initialize()
      {
        return this->verifyAndLog() ? 0 : 1;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::tagDifferentiable()
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::setAbsoluteTolerance(RealT)
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::setSignalIndices()
      {
        this->ws_indices_[0] = ports_.in[GasLoadSignalInputs::pmech].signalVariableIndex();
        return 0;
      }

      /// Signed mass flow entering the gas bus [kg/s].
      template <typename scalar_type, typename index_type>
      scalar_type GasLoad<scalar_type, index_type>::terminalFlow(const ScalarT& pmech) const
      {
        const ScalarT Pm = pmech * (this->va_system_base_ / 1.0e6);
        return -k_f_ * Pm;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateResidual()
      {
        bus_->q() += terminalFlow(ports_.in[GasLoadSignalInputs::pmech].readSignal());
        if (bus_->size() > 0)
        {
          bus_->getResidual().setDataUpdated();
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* GasLoad<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit

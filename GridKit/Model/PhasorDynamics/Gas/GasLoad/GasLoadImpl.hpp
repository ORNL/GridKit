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
       * @brief Construct a turbine fuel withdrawal at a gas bus.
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
                      { return terminalFlow(withdrawalInput().readSignal()); });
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
      index_type GasLoad<scalar_type, index_type>::size()
      {
        return this->size_ = ports_.out[GasLoadSignalOutputs::pgas].connected();
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::allocate()
      {
        size();
        if (auto port = ports_.out[GasLoadSignalOutputs::pgas])
        {
          if (!this->allocated_)
          {
            this->allocateVectors(this->size_);
          }
          this->tag_.assign(1, false);
          this->variable_indices_.assign(1, 0);
          this->residual_indices_.assign(1, 0);
          port.link(this->y_.getData(), &this->getVariableIndex(0));
        }
        this->ws_indices_.assign(1, INVALID_INDEX<IdxT>);
        this->allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GasLoad<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GasLoad");
        checks.check(bus_ != nullptr, "bus terminal is required");
        const auto& power = ports_.in[GasLoadSignalInputs::pmech];
        const auto& fuel  = ports_.in[GasLoadSignalInputs::qfuel];
        checks.check(power.connected() != fuel.connected(), "connect exactly one of pmech and qfuel");
        checks.check(withdrawalInput().linked(), "withdrawal input must have a linked source");
        checks.check(!power || H_ > ZERO<RealT>, "pmech requires positive H");
        checks.check(!power || (std::isfinite(this->va_system_base_) && this->va_system_base_ > ZERO<RealT>),
                     "pmech requires a finite positive system power base");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }
        if (ports_.out[GasLoadSignalOutputs::pgas])
        {
          this->y_.getData()[0] = bus_->p();
          this->y_.setDataUpdated();
          this->yp_.setToZero();
          if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
          {
            this->initializeDependencyTrackingVariableNumbers();
          }
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::tagDifferentiable()
      {
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::setAbsoluteTolerance(RealT)
      {
        if (ports_.out[GasLoadSignalOutputs::pgas])
        {
          this->abs_tol_.setToConst(static_cast<ScalarT>(PRESSURE_ABS_TOL_PA));
        }
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::setSignalIndices()
      {
        this->ws_indices_[0] = withdrawalInput().signalVariableIndex();
        return 0;
      }

      template <typename scalar_type, typename index_type>
      auto GasLoad<scalar_type, index_type>::withdrawalInput() const -> const SignalIn<ScalarT, IdxT>&
      {
        const auto& fuel = ports_.in[GasLoadSignalInputs::qfuel];
        return fuel ? fuel : ports_.in[GasLoadSignalInputs::pmech];
      }

      /// Signed mass flow entering the gas bus [kg/s].
      template <typename scalar_type, typename index_type>
      scalar_type GasLoad<scalar_type, index_type>::terminalFlow(const ScalarT& input) const
      {
        if (ports_.in[GasLoadSignalInputs::qfuel])
        {
          return -input;
        }
        const ScalarT Pm = input * (this->va_system_base_ / 1.0e6);
        return -k_f_ * Pm;
      }

      template <typename scalar_type, typename index_type>
      int GasLoad<scalar_type, index_type>::evaluateResidual()
      {
        bus_->q() += terminalFlow(withdrawalInput().readSignal());
        if (bus_->size() > 0)
        {
          bus_->getResidual().setDataUpdated();
        }
        if (ports_.out[GasLoadSignalOutputs::pgas])
        {
          this->f_.getData()[0] = (bus_->p() - this->y_.getData()[0]) / PASCALS_PER_MPA;
          this->f_.setDataUpdated();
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

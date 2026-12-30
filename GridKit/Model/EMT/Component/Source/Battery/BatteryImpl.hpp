/**
 * @file BatteryImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT battery.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Source/Battery/Battery.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a battery
     *
     * System sizes:
     * - Number of equations = 1
     * - Number of independent variables = 1
     */
    template <typename scalar_type, typename index_type>
    Battery<scalar_type, index_type>::Battery(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[BatteryBuses::vpos] = {.voltage = VPOS, .current = IPOS};
      this->buses_[BatteryBuses::vneg] = {.voltage = VNEG, .current = INEG};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Battery<scalar_type, index_type>::~Battery() = default;

    template <typename scalar_type, typename index_type>
    void Battery<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Battery");

      E_ = reader.readReal(ParameterT::E).value_or(E_);
      R_ = reader.readReal(ParameterT::R).value_or(R_);

      if (!data.initial_values.empty())
      {
        i_ = requireInitialReal(data, InitialValueT::i);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Battery<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Battery");
      bus_ports_.verify(checks, {1, 1});
      checks.check(E_ > ZERO<RealT>, "E must be positive");
      checks.check(R_ > ZERO<RealT>, "R must be positive");
      return checks;
    }

    /// Initialize the current, which is constant.
    template <typename scalar_type, typename index_type>
    int Battery<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      y_.getData()[I] = i_;

      return 0;
    }

    /// Set the tolerance from the system power base and the open-circuit voltage.
    template <typename scalar_type, typename index_type>
    int Battery<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      return abs_tol_.setToConst(rel_tol * this->va_system_base_ / E_);
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Battery<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, const value_type* w, value_type* f) const
    {
      f[I] = -y[I] + (E_ - (w[VPOS] - w[VNEG])) / R_;

      return 0;
    }

    /// Coupling residual, the terminal currents
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Battery<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[IPOS] = y[I];
      h[INEG] = -y[I];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Battery<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Battery<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, [this]
                    { return y_.getData()[I]; });
    }
  } // namespace EMT
} // namespace GridKit

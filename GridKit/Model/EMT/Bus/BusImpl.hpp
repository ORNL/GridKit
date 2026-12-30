/**
 * @file BusImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT bus.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a polyphase bus.
     * @param[in] data Bus identifier, phase data and requested monitors.
     * @post Each phase has one voltage and one current balance.
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(const ModelDataT& data)
      : bus_id_(data.bus_id)
    {
      initializeParameters(data);
      size_ = num_phases_;
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::~Bus() = default;

    /**
     * @brief Read the parameters and any supplied initial values.
     * @param[in] data Model data in terminal order.
     */
    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "Bus");

      num_phases_      = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
      base_voltage_kv_ = reader.readReal(ParameterT::base_voltage_kv).value_or(base_voltage_kv_);

      if (!data.initial_values.empty())
      {
        v_ = requireInitialValue(data, ModelDataT::InitialValues::v, num_phases_);
      }
    }

    /// Register the instantaneous voltage of each phase.
    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::v, num_phases_, [this](IdxT phase)
                    { return y_.getData()[phase]; });
    }

    /// Return the monitor configured by the case.
    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Bus<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Set phase voltages and their time derivatives.
     * @pre The bus vectors have been allocated or bound.
     * @return 0 on success, negative for missing or invalid voltages.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::initialize()
    {
      const int status = v_.initialize({y_.getData(), num_phases_},
                                       {this->yp_.getData(), num_phases_});
      if (status != 0)
      {
        Log::error() << "Expected one finite initial voltage per phase\n";
        return status;
      }
      y_.setDataUpdated();
      return this->yp_.setDataUpdated();
    }

    /// Check the phase count and voltage base.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bus<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bus");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(base_voltage_kv_ > ZERO<RealT>, "Base voltage in kV must be positive");
      return checks;
    }

    /**
     * @brief Scale voltage tolerances by the voltage base in volts.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      return abs_tol_.setToConst(static_cast<ScalarT>(rel_tol * baseVoltage()));
    }
  } // namespace EMT
} // namespace GridKit

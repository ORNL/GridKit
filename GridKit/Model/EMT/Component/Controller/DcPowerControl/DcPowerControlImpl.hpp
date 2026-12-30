/**
 * @file DcPowerControlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT DC-DC converter power control.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Controller/DcPowerControl/DcPowerControl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a DC-DC converter power control
     *
     * System sizes:
     * - Number of equations = 3
     * - Number of independent variables = 3
     */
    template <typename scalar_type, typename index_type>
    DcPowerControl<scalar_type, index_type>::DcPowerControl(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->buses_[DcPowerControlBuses::vlow]           = {.voltage = VLOW};
      this->buses_[DcPowerControlBuses::vneg]           = {.voltage = VNEG};
      this->inputs_[DcPowerControlSignalInputs::i]      = {I, 1};
      this->inputs_[DcPowerControlSignalInputs::pref]   = {PREF, 1};
      this->outputs_[DcPowerControlSignalOutputs::duty] = {DUTY, 1};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    DcPowerControl<scalar_type, index_type>::~DcPowerControl() = default;

    template <typename scalar_type, typename index_type>
    void DcPowerControl<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "DcPowerControl");

      Tp_ = reader.readReal(ParameterT::Tp).value_or(Tp_);
      Kp_ = reader.readReal(ParameterT::Kp).value_or(Kp_);
      Ki_ = reader.readReal(ParameterT::Ki).value_or(Ki_);

      if (!data.initial_values.empty())
      {
        i_    = requireInitialReal(data, InitialValueT::i);
        pref_ = requireInitialReal(data, InitialValueT::pref);
        duty_ = requireInitialReal(data, InitialValueT::duty);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks DcPowerControl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("DcPowerControl");
      bus_ports_.verify(checks, {1, 1});
      checks.check(Tp_ > ZERO<RealT>, "Tp must be positive");
      checks.check(Kp_ > ZERO<RealT> && Ki_ > ZERO<RealT>, "Kp and Ki must be positive");
      return checks;
    }

    /// Initialize the measured power, and recover the integral state from the duty ratio.
    template <typename scalar_type, typename index_type>
    int DcPowerControl<scalar_type, index_type>::initialize()
    {
      const RealT vlow = bus_ports_[DcPowerControlBuses::vlow].initialVoltage().values[0][0];
      const RealT vneg = bus_ports_[DcPowerControlBuses::vneg].initialVoltage().values[0][0];

      auto* y = y_.getData();
      auto* w = w_.getData();

      w[I]    = i_;
      w[PREF] = pref_;

      yp_.setToZero();

      y[P]    = (vlow - vneg) * i_ / this->va_system_base_;
      y[X]    = duty_;
      y[DUTY] = duty_;

      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int DcPowerControl<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type p = (w[VLOW] - w[VNEG]) * w[I] / this->va_system_base_;

      // A higher duty ratio reduces the current from the low side
      const value_type duty = y[X] + Kp_ * (y[P] - w[PREF]);

      f[P]    = -yp[P] + (p - y[P]) / Tp_;
      f[X]    = -yp[X] + Ki_ / Kp_ * (y[DUTY] - y[X]);
      f[DUTY] = -y[DUTY] + Math::clamp(duty, ZERO<RealT>, ONE<RealT>);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* DcPowerControl<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void DcPowerControl<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::p, [this]
                    { return y_.getData()[P]; });
      monitor_->set(VariableT::x, [this]
                    { return y_.getData()[X]; });
      monitor_->set(VariableT::duty, [this]
                    { return y_.getData()[DUTY]; });
    }
  } // namespace EMT
} // namespace GridKit

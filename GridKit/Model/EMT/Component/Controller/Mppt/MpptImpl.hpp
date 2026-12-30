/**
 * @file MpptImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT maximum power point tracking.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Controller/Mppt/Mppt.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a maximum power point tracking
     *
     * System sizes:
     * - Number of equations = 5
     * - Number of independent variables = 5
     */
    template <typename scalar_type, typename index_type>
    Mppt<scalar_type, index_type>::Mppt(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();

      this->buses_[MpptBuses::vpos]           = {.voltage = VPOS};
      this->buses_[MpptBuses::vneg]           = {.voltage = VNEG};
      this->inputs_[MpptSignalInputs::i]      = {I, 1};
      this->outputs_[MpptSignalOutputs::pref] = {PREF, 1};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Mppt<scalar_type, index_type>::~Mppt() = default;

    template <typename scalar_type, typename index_type>
    void Mppt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Mppt");

      Tp_   = reader.readReal(ParameterT::Tp).value_or(Tp_);
      Veps_ = reader.readReal(ParameterT::Veps).value_or(Veps_);
      Km_   = reader.readReal(ParameterT::Km).value_or(Km_);
      Kp_   = reader.readReal(ParameterT::Kp).value_or(Kp_);
      Ki_   = reader.readReal(ParameterT::Ki).value_or(Ki_);

      if (!data.initial_values.empty())
      {
        i_    = requireInitialReal(data, InitialValueT::i);
        pref_ = requireInitialReal(data, InitialValueT::pref);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Mppt<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Mppt");
      bus_ports_.verify(checks, {1, 1});
      checks.check(Tp_ > ZERO<RealT> && Veps_ > ZERO<RealT> && Km_ > ZERO<RealT>, "Tp, Veps and Km must be positive");
      checks.check(Kp_ > ZERO<RealT> && Ki_ > ZERO<RealT>, "Kp and Ki must be positive");
      return checks;
    }

    /// Initialize the measurements and the voltage reference from the array, and recover the integral state from the power order.
    template <typename scalar_type, typename index_type>
    int Mppt<scalar_type, index_type>::initialize()
    {
      const RealT vpos = bus_ports_[MpptBuses::vpos].initialVoltage().values[0][0];
      const RealT vneg = bus_ports_[MpptBuses::vneg].initialVoltage().values[0][0];

      auto* y = y_.getData();

      w_.getData()[I] = i_;

      yp_.setToZero();

      y[V]    = vpos - vneg;
      y[P]    = y[V] * i_ / this->va_system_base_;
      y[VREF] = y[V];
      y[X]    = pref_;
      y[PREF] = pref_;

      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Mppt<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type v  = w[VPOS] - w[VNEG];
      const value_type dv = v - y[V];
      const value_type dp = v * w[I] / this->va_system_base_ - y[P];

      // The ripple of the converter gives the slope of the power against the voltage
      f[V]    = -yp[V] + dv / Tp_;
      f[P]    = -yp[P] + dp / Tp_;
      f[VREF] = -yp[VREF] + Km_ * dp * dv / (dv * dv + Veps_ * Veps_);
      f[X]    = -yp[X] + Ki_ * (y[V] - y[VREF]);
      f[PREF] = -y[PREF] + y[X] + Kp_ * (y[V] - y[VREF]);

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Mppt<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Mppt<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::v, [this]
                    { return y_.getData()[V]; });
      monitor_->set(VariableT::p, [this]
                    { return y_.getData()[P]; });
      monitor_->set(VariableT::vref, [this]
                    { return y_.getData()[VREF]; });
      monitor_->set(VariableT::x, [this]
                    { return y_.getData()[X]; });
      monitor_->set(VariableT::pref, [this]
                    { return y_.getData()[PREF]; });
    }
  } // namespace EMT
} // namespace GridKit

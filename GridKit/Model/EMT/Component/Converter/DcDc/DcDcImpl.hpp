/**
 * @file DcDcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT DC-DC converter.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/DcDc/DcDc.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a DC-DC converter
     *
     * System sizes:
     * - Number of equations = 2
     * - Number of independent variables = 2
     */
    template <typename scalar_type, typename index_type>
    DcDc<scalar_type, index_type>::DcDc(const ModelDataT& data)
      : pwm_(Model::ParameterReader(data, "DcDc"))
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[DcDcBuses::vpos]         = {.voltage = VPOS, .current = IPOS};
      this->buses_[DcDcBuses::vneg]         = {.voltage = VNEG, .current = INEG};
      this->buses_[DcDcBuses::vlow]         = {.voltage = VLOW, .current = ILOW};
      this->inputs_[DcDcSignalInputs::duty] = {DUTY, 1};
      this->outputs_[DcDcSignalOutputs::i]  = {I, 1};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    DcDc<scalar_type, index_type>::~DcDc() = default;

    template <typename scalar_type, typename index_type>
    void DcDc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "DcDc");

      R_ = reader.readReal(ParameterT::R).value_or(R_);
      L_ = reader.readReal(ParameterT::L).value_or(L_);

      if (!data.initial_values.empty())
      {
        duty_ = requireInitialReal(data, InitialValueT::duty);
        i_    = requireInitialReal(data, InitialValueT::i);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks DcDc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("DcDc");
      bus_ports_.verify(checks, {1, 1, 1});
      checks.check(R_ >= ZERO<RealT>, "R must be nonnegative");
      checks.check(L_ > ZERO<RealT>, "L must be positive");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /// Initialize the slope of the inductor current from the switching function at the initial time.
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();

      const RealT vpos = bus_ports_[DcDcBuses::vpos].initialVoltage().values[0][0];
      const RealT vneg = bus_ports_[DcDcBuses::vneg].initialVoltage().values[0][0];
      const RealT vlow = bus_ports_[DcDcBuses::vlow].initialVoltage().values[0][0];

      auto* y  = y_.getData();
      auto* yp = yp_.getData();

      w_.getData()[DUTY] = duty_;

      const RealT m = TWO<RealT> * duty_ - ONE<RealT>;
      pwm_.switching(&m, time_, y + S);

      y[I]  = i_;
      yp[I] = (vlow - vneg - y[S] * (vpos - vneg) - R_ * i_) / L_;

      return 0;
    }

    /// Set the tolerance of the current from the system power base and the base voltage of the low side.
    template <typename scalar_type, typename index_type>
    int DcDc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(rel_tol);
      abs_tol_.getData()[I] = rel_tol * this->va_system_base_ / bus_ports_[DcDcBuses::vlow].baseVoltage();
      return 0;
    }

    /**
     * @brief Internal residual
     *
     * @tparam series Series of the modulation as a constant, none for the one that the carrier selects
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type, PwmSeries... series>
    [[gnu::always_inline]] inline int DcDc<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type m = TWO<RealT> * w[DUTY] - ONE<RealT>;
      value_type       s;
      pwm_.template switching<value_type, series...>(&m, time_, &s);

      const value_type pole = w[VNEG] + y[S] * (w[VPOS] - w[VNEG]);

      f[I] = -yp[I] + (w[VLOW] - pole - R_ * y[I]) / L_;
      f[S] = -y[S] + s;

      return 0;
    }

    /// Coupling residual, the currents of the rails and of the low side
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int DcDc<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[IPOS] = y[S] * y[I];
      h[INEG] = (ONE<RealT> - y[S]) * y[I];
      h[ILOW] = -y[I];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* DcDc<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void DcDc<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, [this]
                    { return y_.getData()[I]; });
      monitor_->set(VariableT::s, [this]
                    { return y_.getData()[S]; });
    }
  } // namespace EMT
} // namespace GridKit

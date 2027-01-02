/**
 * @file VoltageSourceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT voltage source.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a polyphase voltage source.
     * @param[in] data Model parameters and identity.
     * @post Admittance voltages precede injected currents and memory states.
     */
    template <typename scalar_type, typename index_type>
    VoltageSource<scalar_type, index_type>::VoltageSource(const ModelDataT& data)
      : admittance_(Model::ParameterReader(data, "VoltageSource")
                        .template read<VectorFitData<RealT, IdxT>>(ModelDataT::Parameters::Y)
                        .value_or(VectorFitData<RealT, IdxT>{})),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);

      i_offset_                                     = num_phases_;
      y_offset_                                     = i_offset_ + num_phases_;
      size_                                         = y_offset_ + admittance_.size();
      this->w_size_                                 = num_phases_;
      this->h_size_                                 = num_phases_;
      this->buses_[VoltageSourceBuses::bus]         = {.voltage = 0, .current = 0};
      this->outputs_[VoltageSourceSignalOutputs::i] = {i_offset_, num_phases_};

      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    VoltageSource<scalar_type, index_type>::~VoltageSource() = default;

    /**
     * @brief Read the case parameters.
     * @param[in] data Model data in local order.
     */
    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "VoltageSource");

      num_phases_ = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
      E_          = reader.readReals(ParameterT::E).value_or(E_);
      phi_        = reader.readReals(ParameterT::phi).value_or(std::vector<RealT>(num_phases_));
      omega_      = reader.readReal(ParameterT::omega).value_or(omega_);
    }

    /// Read the initial current in local order.
    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::setInitialValues(const DeviceState<RealT>& state)
    {
      const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);
      i_ = values.read(ModelDataT::InitialValues::i).value();
    }

    /// Check phase data, the terminal width and the admittance dimensions.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks VoltageSource<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("VoltageSource");
      bus_ports_.verify(checks, {num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(E_.size() == num_phases_ && phi_.size() == num_phases_,
                   "E and phi must each have one value per phase");
      checks.check(std::ranges::all_of(E_, [](RealT E)
                                       { return E >= ZERO<RealT>; }),
                   "RMS source voltages E must be nonnegative");
      checks.check(omega_ >= ZERO<RealT>, "Angular frequency omega must be nonnegative");
      checks.check(admittance_.numOutputs() == num_phases_
                       && admittance_.numInputs() == num_phases_,
                   "Admittance matrix Y must have one row and column per phase");
      const auto admittance_checks = admittance_.verify();
      for (const auto& error : admittance_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Initialize the admittance from the source and bus voltages.
     * @pre The terminals are connected and the model vectors are bound.
     * @return 0 on success, negative for missing or inconsistent data.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::initialize()
    {
      const auto v = bus_ports_[VoltageSourceBuses::bus].initialVoltage();
      if (v.values.size() != num_phases_)
      {
        Log::error() << "VoltageSource: expected one initial voltage per phase\n";
        return -1;
      }

      // A zero source acts as an admittance to ground at the bus frequency.
      InitialValue<RealT> u{v.omega, {}};
      if (!v.sameFrequency(omega_)
          && std::ranges::any_of(E_, [](RealT E)
                                 { return E > ZERO<RealT>; }))
      {
        if (std::ranges::any_of(v.values, [](const auto& value)
                                { return value != Pair<RealT>{}; }))
        {
          Log::error() << "VoltageSource: source and bus frequencies disagree\n";
          return -1;
        }
        u.omega = omega_;
      }
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT peak = std::numbers::sqrt2_v<RealT> * E_[phase];
        const RealT real = peak * std::cos(phi_[phase]);
        const RealT imag = omega_ == ZERO<RealT> ? ZERO<RealT> : peak * std::sin(phi_[phase]);
        u.values.push_back({real - v.values[phase][0], imag - v.values[phase][1]});
      }

      InitialValue<RealT> y;
      InitialValue<RealT> current;
      if (const int status = admittance_.initialize(u, y, current))
      {
        return status;
      }
      if (const int status = this->initializeVariables(0, num_phases_, u))
      {
        return status;
      }
      if (const int status = this->initializeVariables(i_offset_, num_phases_, i_))
      {
        return status;
      }
      if (const int status = this->initializeVariables(y_offset_, admittance_.size(), y))
      {
        return status;
      }
      if (!current.matches(i_))
      {
        Log::error() << "VoltageSource: current disagrees with the admittance response\n";
        return -1;
      }
      return 0;
    }

    /**
     * @brief Scale tolerances by the voltage and current bases.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base  = bus_ports_[VoltageSourceBuses::bus].baseVoltage();
      auto*       abs_tol = abs_tol_.getData();
      std::fill_n(abs_tol, num_phases_, rel_tol * v_base);
      std::fill_n(abs_tol + i_offset_, num_phases_, rel_tol * this->va_system_base_ / v_base);
      admittance_.setAbsoluteTolerance(abs_tol, abs_tol + y_offset_);
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate the source voltage, injected current and memory equations.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Admittance voltages, injected currents and memory states.
     * @param[in] yp Time derivatives of y.
     * @param[in] w Bus voltages in terminal order.
     * @param[out] f Voltage and current balances followed by memory residuals.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int VoltageSource<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y,
        const value_type* yp,
        const value_type* w,
        value_type*       f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT angle    = omega_ * this->time_ + phi_[phase];
        const RealT source   = std::numbers::sqrt2_v<RealT> * E_[phase] * std::cos(angle);
        f[phase]             = -y[phase] + source - w[phase];
        f[i_offset_ + phase] = -y[i_offset_ + phase];
      }
      admittance_.evaluate(y + y_offset_, yp + y_offset_, y, yp, f + y_offset_, f + i_offset_);
      return 0;
    }

    /**
     * @brief Contribute the source currents to the bus balances.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Admittance voltages, injected currents and memory states.
     * @param[out] h Current injections in terminal order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int VoltageSource<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y,
        const value_type*,
        const value_type*,
        value_type* h) const
    {
      std::copy_n(y + i_offset_, num_phases_, h);
      return 0;
    }

    /// Return the monitor of this device.
    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* VoltageSource<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /// Register admittance voltages and injected currents in terminal order.
    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::u, num_phases_, [this](IdxT phase)
                    { return y_.getData()[phase]; });
      monitor_->set(VariableT::i, num_phases_, [this](IdxT phase)
                    { return y_.getData()[i_offset_ + phase]; });
    }
  } // namespace EMT
} // namespace GridKit

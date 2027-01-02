/**
 * @file LoadZImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT impedance load.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a polyphase impedance load.
     * @param[in] data Impedance and phase data.
     * @post The currents precede the impedance memory states.
     */
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : z_(Model::ParameterReader(data, "LoadZ")
               .template read<VectorFitData<RealT, IdxT>>(ModelDataT::Parameters::Z)
               .value_or(VectorFitData<RealT, IdxT>{})),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);

      z_offset_                             = num_phases_;
      size_                                 = z_offset_ + z_.size();
      this->w_size_                         = num_phases_;
      this->h_size_                         = num_phases_;
      this->buses_[LoadZBuses::bus]         = {.voltage = 0, .current = 0};
      this->outputs_[LoadZSignalOutputs::i] = {0, num_phases_};

      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::~LoadZ() = default;

    /**
     * @brief Read the case parameters.
     * @param[in] data Model data in terminal order.
     */
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "LoadZ");

      num_phases_ = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
    }

    /**
     * @brief Set the current injections and the DC integrals.
     * @param[in] state Initial values by name.
     * @throws std::invalid_argument for missing required or unknown state fields.
     */
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setInitialValues(const DeviceState<RealT>& state)
    {
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);

      i_ = values.read(InitialValueT::i).value();
      q_ = values.read(InitialValueT::q).value_or(InitialValue<RealT>{});
    }

    /// Check the terminal width, impedance dimensions and coefficients.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadZ");
      bus_ports_.verify(checks, {num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(z_.numOutputs() == num_phases_ && z_.numInputs() == num_phases_,
                   "Impedance matrix Z must have one row and column per phase");
      const auto z_checks = z_.verify();
      for (const auto& error : z_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Initialize the current and impedance memory states.
     * @pre The bus is connected and the load vectors are bound.
     * @return 0 on success, negative for missing or inconsistent data.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      InitialValue<RealT> z;
      InitialValue<RealT> voltage;
      if (const int status = this->initializeVariables(0, num_phases_, i_))
      {
        return status;
      }
      if (const int status = z_.initialize(i_, z, voltage, q_))
      {
        return status;
      }
      if (const int status = this->initializeVariables(z_offset_, z_.size(), z))
      {
        return status;
      }
      for (auto& value : voltage.values)
      {
        value = {-value[0], -value[1]};
      }
      if (!voltage.matches(bus_ports_[LoadZBuses::bus].initialVoltage()))
      {
        Log::error() << "LoadZ: current and impedance disagree with the bus voltage\n";
        return -1;
      }
      return 0;
    }

    /**
     * @brief Scale current and memory tolerances by the base current.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus     = bus_ports_[LoadZBuses::bus];
      auto*       abs_tol = abs_tol_.getData();
      std::fill_n(abs_tol, num_phases_, rel_tol * this->va_system_base_ / bus.baseVoltage());
      z_.setAbsoluteTolerance(abs_tol, abs_tol + z_offset_);
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate the voltage balance and impedance memory equations.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Injected currents followed by memory states.
     * @param[in] yp Time derivatives of y.
     * @param[in] w Bus voltages in terminal order.
     * @param[out] f Negative sum of bus and impedance voltages, then memory residuals.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LoadZ<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y,
        const value_type* yp,
        const value_type* w,
        value_type*       f) const
    {
      std::copy_n(w, num_phases_, f);
      z_.evaluate(y + z_offset_, yp + z_offset_, y, yp, f + z_offset_, f);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[phase] = -f[phase];
      }
      return 0;
    }

    /**
     * @brief Contribute the load currents to the bus balances.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Injected currents followed by memory states.
     * @param[out] h Current injections in terminal order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LoadZ<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, const value_type*, const value_type*, value_type* h) const
    {
      std::copy_n(y, num_phases_, h);
      return 0;
    }

    /// Return the monitor of the phase currents.
    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LoadZ<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /// Register the instantaneous current of each phase.
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, num_phases_, [this](IdxT phase)
                    { return y_.getData()[phase]; });
    }
  } // namespace EMT
} // namespace GridKit

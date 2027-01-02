/**
 * @file VariableCapacitor.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Test model with a signal input and output that uses the derivative of the bus voltage.
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <memory>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class VariableCapacitorParameters : size_t
    {
      num_phases, ///< Number of phases
    };

    enum class VariableCapacitorBuses : size_t
    {
      bus,
    };

    enum class VariableCapacitorSignalInputs : size_t
    {
      u, ///< Command for the square root of the capacitance of each phase
    };

    enum class VariableCapacitorSignalOutputs : size_t
    {
      c, ///< Capacitance of each phase [F]
    };

    enum class VariableCapacitorMonitorableVariables : size_t
    {
      i, ///< Current injected into each bus phase [A]
    };

    enum class VariableCapacitorInitialValues : size_t
    {
      x, ///< Filter state
    };

    template <typename real_type, typename index_type>
    using VariableCapacitorData =
        ComponentData<real_type,
                      index_type,
                      VariableCapacitorParameters,
                      VariableCapacitorBuses,
                      VariableCapacitorSignalInputs,
                      VariableCapacitorSignalOutputs,
                      VariableCapacitorMonitorableVariables,
                      VariableCapacitorInitialValues>;

    inline constexpr ComponentManifest<VariableCapacitorParameters,
                                       VariableCapacitorBuses,
                                       VariableCapacitorSignalInputs,
                                       VariableCapacitorSignalOutputs,
                                       VariableCapacitorMonitorableVariables,
                                       VariableCapacitorInitialValues>
        VARIABLE_CAPACITOR_MANIFEST{
            .class_name     = "VariableCapacitor",
            .description    = "Variable capacitor",
            .parameters     = {{{VariableCapacitorParameters::num_phases, "-", "N", "Number of phases"}}},
            .buses          = {{{VariableCapacitorBuses::bus, "Bus"}}},
            .inputs         = {{{VariableCapacitorSignalInputs::u, "Command"}}},
            .outputs        = {{{VariableCapacitorSignalOutputs::c, "Capacitance"}}},
            .monitors       = {{{VariableCapacitorMonitorableVariables::i, "A", "Current injection"}}},
            .initial_values = {{{VariableCapacitorInitialValues::x, "-", "Filter state"}}},
        };

    /// Capacitor with `dx/dt = u - x` and `c = x^2`, which injects `-c dv/dt` into each phase
    template <typename scalar_type, typename index_type>
    class VariableCapacitor : public Device<scalar_type, index_type, VariableCapacitor, VariableCapacitorData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::w_size_;
      using Component<scalar_type, index_type>::h_size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::w_;
      using Device<scalar_type, index_type, VariableCapacitor, VariableCapacitorData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = VariableCapacitorData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = VARIABLE_CAPACITOR_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<VariableCapacitor, VariableCapacitorData>;

    public:
      explicit VariableCapacitor(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        const Model::ParameterReader reader(data, "VariableCapacitor");
        num_phases_ = reader.readInteger(ModelDataT::Parameters::num_phases).value_or(num_phases_);

        x_offset_ = num_phases_;
        size_     = x_offset_ + num_phases_;

        u_offset_ = dv_offset_ + num_phases_;
        w_size_   = u_offset_ + num_phases_;
        h_size_   = num_phases_;

        this->buses_[VariableCapacitorBuses::bus]         = {.derivative = dv_offset_,
                                                             .current    = i_offset_};
        this->inputs_[VariableCapacitorSignalInputs::u]   = {u_offset_, num_phases_};
        this->outputs_[VariableCapacitorSignalOutputs::c] = {c_offset_, num_phases_};

        monitor_->set(ModelDataT::MonitorableVariables::i, num_phases_, [this](IdxT phase)
                      {
                        const auto& bus = bus_ports_[ModelDataT::Buses::bus];
                        return -y_.getData()[c_offset_ + phase] * bus.voltageDerivative(phase); });
      }

      void setInitialValues(const DeviceState<RealT>& state) override
      {
        const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);
        x_ = values.read(ModelDataT::InitialValues::x).value();
      }

      Model::ConfigurationChecks verify() const override
      {
        Model::ConfigurationChecks checks("VariableCapacitor");
        bus_ports_.verify(checks, {num_phases_});
        return checks;
      }

      /// The filter state determines the capacitance published to other devices.
      int initialize() override
      {
        if (x_.omega != ZERO<RealT>)
        {
          return -1;
        }
        if (const int status = this->initializeVariables(x_offset_, num_phases_, x_))
        {
          return status;
        }
        auto* y = y_.getData();
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          const auto x         = y[x_offset_ + phase];
          y[c_offset_ + phase] = x * x;
        }
        return y_.setDataUpdated();
      }

      int initializeFromInputs() override
      {
        const auto* y  = y_.getData();
        const auto* w  = w_.getData();
        auto*       yp = this->yp_.getData();
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          const auto x          = y[x_offset_ + phase];
          const auto dx         = w[u_offset_ + phase] - x;
          yp[x_offset_ + phase] = dx;
          yp[c_offset_ + phase] = TWO<RealT> * x * dx;
        }
        return this->yp_.setDataUpdated();
      }

      // Test both recoverable and unrecoverable evaluation failures.
      int internal_status{0};
      int coupling_status{0};

      template <typename value_type>
      int evaluateInternalResidual(const value_type* y,
                                   const value_type* yp,
                                   const value_type* w,
                                   value_type*       f) const
      {
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          f[c_offset_ + phase] = -y[c_offset_ + phase] + y[x_offset_ + phase] * y[x_offset_ + phase];
          f[x_offset_ + phase] = -yp[x_offset_ + phase] - y[x_offset_ + phase] + w[u_offset_ + phase];
        }
        return internal_status;
      }

      template <typename value_type>
      int evaluateCouplingResidual(const value_type* y,
                                   const value_type*,
                                   const value_type* w,
                                   value_type*       h) const
      {
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          h[i_offset_ + phase] = -y[c_offset_ + phase] * w[dv_offset_ + phase];
        }
        return coupling_status;
      }

      /// The model is nonlinear, so its partials are evaluated at every call.
      int evaluateJacobian() override
      {
        const int status = this->evaluatePartials(*this);
        return status == 0 ? this->constructCoo() : status;
      }

      const Model::VariableMonitorBase* getMonitor() const override
      {
        return monitor_.get();
      }

    private:
      IdxT num_phases_{0};

      InitialValue<RealT> x_;

      IdxT c_offset_{0};
      IdxT x_offset_{0};
      IdxT dv_offset_{0};
      IdxT u_offset_{0};
      IdxT i_offset_{0};

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit

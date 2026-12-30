/**
 * @file FrequencySensorImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the frequency sensor.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/FrequencySensor/FrequencySensor.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/FrequencySensor/FrequencySensorData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a frequency sensor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      FrequencySensor<scalar_type, index_type>::FrequencySensor(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<FrequencySensorInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<FrequencySensorExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<FrequencySensorCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      FrequencySensor<scalar_type, index_type>::~FrequencySensor() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<FrequencySensorSignalOutputs::freq>())
        {
          port.link(&h[FREQ], &h_indices[FREQ]);
        }
        return 0;
      }

      /**
       * @brief Validate the FrequencySensor configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks FrequencySensor<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("FrequencySensor");

        bus_ports_.verify(checks, this->parent_);

        checks.check(freq_system_base_ > ZERO<RealT>, "system frequency base must be positive");
        checks.check(T_ > ZERO<RealT>, "T must be positive");
        checks.check(Vmin_ > ZERO<RealT>, "Vmin must be positive");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "FrequencySensor: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w_.setDataUpdated();

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        if (!(vr * vr + vi * vi > Vmin_ * Vmin_))
        {
          Log::error() << "FrequencySensor: initial bus voltage must exceed Vmin\n";
          return 1;
        }

        y[THETA] = std::atan2(vi, vr);
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[FREQ] = freq_;
        h_.setDataUpdated();

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[THETA] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::setIndices()
      {
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void FrequencySensor<scalar_type, index_type>::gather()
      {
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int FrequencySensor<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* FrequencySensor<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int FrequencySensor<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        f[THETA] = -yp[THETA] + angleRate(y[THETA], w[VR], w[VI]);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int FrequencySensor<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT* w,
          ScalarT*       h)
      {
        static constexpr auto two_pi = TWO<RealT> * std::numbers::pi_v<RealT>;

        h[FREQ] = ONE<RealT> + angleRate(y[THETA], w[VR], w[VI]) / (two_pi * freq_system_base_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Evaluate the rate of the tracked angle
       *
       * The rate is zero at or below the minimum measurable voltage.
       *
       * @param[in] theta Tracked voltage angle.
       * @param[in] vr Bus voltage, real component.
       * @param[in] vi Bus voltage, imaginary component.
       * @return Rate of the tracked angle in radians per second.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type FrequencySensor<scalar_type, index_type>::angleRate(ScalarT theta, ScalarT vr, ScalarT vi) const
      {
        const ScalarT cos_theta = std::cos(theta);
        const ScalarT sin_theta = std::sin(theta);
        const ScalarT vd        = vr * cos_theta + vi * sin_theta;
        const ScalarT vq        = vi * cos_theta - vr * sin_theta;
        const RealT   energized = static_cast<RealT>(vr * vr + vi * vi > Vmin_ * Vmin_);

        return std::atan2(energized * vq, energized * vd + (ONE<RealT> - energized)) / T_;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void FrequencySensor<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "FrequencySensor");
        const Model::ParameterReader    reader(data, "FrequencySensor");

        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

        T_    = reader.readReal(Params::T).value_or(T_);
        Vmin_ = reader.readReal(Params::Vmin).value_or(Vmin_);
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void FrequencySensor<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::freq, [this]
                      { return h_.getData()[FREQ]; });
      }
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit

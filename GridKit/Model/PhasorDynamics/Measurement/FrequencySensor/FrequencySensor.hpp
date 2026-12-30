/**
 * @file FrequencySensor.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the frequency sensor.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Measurement/FrequencySensor/FrequencySensorData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Measurement
    {
      /// Internal variables of a `FrequencySensor`.
      enum class FrequencySensorInternalVariables : size_t
      {
        THETA, ///< \f$\hat{\theta}\f$ Tracked voltage angle
      };

      /// External variables of a `FrequencySensor`.
      enum class FrequencySensorExternalVariables : size_t
      {
        VR, ///< \f$V_r\f$ Bus voltage, real component
        VI, ///< \f$V_i\f$ Bus voltage, imaginary component
      };

      /// Coupling terms of a `FrequencySensor`.
      enum class FrequencySensorCouplingTerms : size_t
      {
        FREQ, ///< \f$f\f$ Absolute bus frequency
      };

      /**
       * @brief Estimates absolute bus frequency from the voltage phasor using a first-order angle tracker.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class FrequencySensor : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename FrequencySensorData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<FrequencySensor, FrequencySensorData>;

        static constexpr auto THETA = static_cast<size_t>(FrequencySensorInternalVariables::THETA);

        static constexpr auto VR = static_cast<size_t>(FrequencySensorExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(FrequencySensorExternalVariables::VI);

        static constexpr auto FREQ = static_cast<size_t>(FrequencySensorCouplingTerms::FREQ);

      public:
        static constexpr const auto& manifest = FREQUENCY_SENSOR_MANIFEST;

        explicit FrequencySensor(const ModelDataT& data);
        ~FrequencySensor() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

        SignalPortsT& getPorts()
        {
          return ports_;
        }

        const Model::VariableMonitorBase* getMonitor() const override;

        __attribute__((always_inline)) inline int evaluateInternalResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       f);

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();

        /// Evaluate the rate of the tracked angle.
        __attribute__((always_inline)) inline ScalarT angleRate(ScalarT theta, ScalarT vr, ScalarT vi) const;

        RealT freq_{ONE<RealT>};
        RealT T_{static_cast<RealT>(0.05)};
        RealT Vmin_{static_cast<RealT>(1.0e-8)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Measurement
  } // namespace PhasorDynamics
} // namespace GridKit

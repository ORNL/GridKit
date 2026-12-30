/**
 * @file Locti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LOCTI relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LOCTI/LoctiData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Locti`.
      enum class LoctiInternalVariables : size_t
      {
        X, ///< \f$x\f$ Normalized timer
        S, ///< \f$s\f$ Trip command
      };

      /// External variables of a `Locti`.
      enum class LoctiExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Measured current, real component
        II, ///< \f$I_i\f$ Measured current, imaginary component
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class LoctiCouplingTerms : size_t
      {
      };

      /**
       * @brief LOCTI is an inverse-time overcurrent relay that trips a line.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Locti : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename LoctiData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Locti, LoctiData>;

        static constexpr auto X = static_cast<size_t>(LoctiInternalVariables::X);
        static constexpr auto S = static_cast<size_t>(LoctiInternalVariables::S);

        static constexpr auto IR = static_cast<size_t>(LoctiExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(LoctiExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(LoctiExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(LoctiExternalVariables::VI);

        static constexpr size_t POINTS = 6;

        /// Voltage and current products below this level give no direction
        static constexpr RealT EPSILON_S = static_cast<RealT>(1.0e-6);
        /// Travel over which the reset stops
        static constexpr RealT DELTA_X   = static_cast<RealT>(1.0e-2);
        /// Scale of the multiple of the pickup current in the curve
        static constexpr RealT K_M       = static_cast<RealT>(100.0);

      public:
        static constexpr const auto& manifest = LOCTI_MANIFEST;

        explicit Locti(const ModelDataT& data);
        ~Locti() override;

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

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline ScalarT alarm(ScalarT x) const;

        RealT                     trip_{ZERO<RealT>};
        RealT                     ir_{ZERO<RealT>};
        RealT                     ii_{ZERO<RealT>};
        IdxT                      Monitor_{1};
        RealT                     ThresholdCurrent_{static_cast<RealT>(5.0)};
        RealT                     Tdm_{ONE<RealT>};
        RealT                     BreakerTime_{static_cast<RealT>(0.05)};
        std::array<RealT, POINTS> M_{1.0, 1.5, 2.0, 3.0, 5.0, 10.0};
        std::array<RealT, POINTS> Tm_{3600.0, 16.0, 7.0, 3.0, 1.3, 0.7};
        RealT                     ResetTime_{static_cast<RealT>(20.0)};
        IdxT                      t3trip_{0};
        IdxT                      direct_{0};
        RealT                     CharAng_{static_cast<RealT>(60.0)};

        /// Derived from the parameters and the initial operating point
        RealT trips_{ZERO<RealT>};
        RealT directional_{ZERO<RealT>};
        RealT cos_char_{ZERO<RealT>};
        RealT sin_char_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Tiocrs.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TIOCRS relay model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TIOCRS/TiocrsData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Tiocrs`.
      enum class TiocrsInternalVariables : size_t
      {
        X, ///< \f$x\f$ Normalized timer
        S, ///< \f$s\f$ Trip command
      };

      /// External variables of a `Tiocrs`.
      enum class TiocrsExternalVariables : size_t
      {
        IR, ///< \f$I_r\f$ Measured current, real component
        II, ///< \f$I_i\f$ Measured current, imaginary component
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class TiocrsCouplingTerms : size_t
      {
      };

      /**
       * @brief TIOCRS is an inverse-time overcurrent relay that trips a line.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tiocrs : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_system_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename TiocrsData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tiocrs, TiocrsData>;

        static constexpr auto X = static_cast<size_t>(TiocrsInternalVariables::X);
        static constexpr auto S = static_cast<size_t>(TiocrsInternalVariables::S);

        static constexpr auto IR = static_cast<size_t>(TiocrsExternalVariables::IR);
        static constexpr auto II = static_cast<size_t>(TiocrsExternalVariables::II);
        static constexpr auto VR = static_cast<size_t>(TiocrsExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(TiocrsExternalVariables::VI);

        /// Voltage and current products below this level give no direction
        static constexpr RealT EPSILON_S = static_cast<RealT>(1.0e-6);
        /// Travel over which the reset stops
        static constexpr RealT DELTA_X   = static_cast<RealT>(1.0e-2);
        /// Largest multiple of the pickup current of the curve
        static constexpr RealT M_MAX     = static_cast<RealT>(30.0);

      public:
        static constexpr const auto& manifest = TIOCRS_MANIFEST;

        explicit Tiocrs(const ModelDataT& data);
        ~Tiocrs() override;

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

        RealT shortestTripTime() const;

        __attribute__((always_inline)) inline ScalarT alarm(ScalarT x) const;
        __attribute__((always_inline)) inline ScalarT insideZone(ScalarT v2, ScalarT zi2, ScalarT positive, ScalarT negative) const;

        RealT trip_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT kv_{static_cast<RealT>(230.0)};
        IdxT  Monitor_{1};
        IdxT  CurveType_{1};
        RealT ThresholdCurrent_{static_cast<RealT>(2000.0)};
        RealT BreakerTime_{static_cast<RealT>(0.05)};
        RealT Tdm_{ONE<RealT>};
        RealT ResetTime_{static_cast<RealT>(21.6)};
        RealT p_{static_cast<RealT>(2.0)};
        RealT A_{static_cast<RealT>(19.61)};
        RealT B_{static_cast<RealT>(0.491)};
        RealT C_{ZERO<RealT>};
        RealT D_{ZERO<RealT>};
        RealT E_{ZERO<RealT>};
        IdxT  t3trip_{0};
        IdxT  direct_{0};
        RealT CharAng_{static_cast<RealT>(60.0)};
        IdxT  func_{0};
        RealT Rf_{static_cast<RealT>(100.0)};
        RealT Rr_{static_cast<RealT>(100.0)};
        RealT PLAF_{static_cast<RealT>(30.0)};
        RealT NLAF_{static_cast<RealT>(-30.0)};
        RealT PLAR_{static_cast<RealT>(150.0)};
        RealT NLAR_{static_cast<RealT>(210.0)};

        /// Derived from the parameters and the initial operating point
        RealT trips_{ZERO<RealT>};
        RealT directional_{ZERO<RealT>};
        RealT encroachment_{ZERO<RealT>};
        RealT ieee_{ZERO<RealT>};
        RealT iac_{ZERO<RealT>};
        RealT pickup_{ZERO<RealT>};
        RealT z_forward_{ZERO<RealT>};
        RealT z_reverse_{ZERO<RealT>};
        RealT cos_char_{ZERO<RealT>};
        RealT sin_char_{ZERO<RealT>};
        RealT cos_plaf_{ZERO<RealT>};
        RealT sin_plaf_{ZERO<RealT>};
        RealT cos_nlaf_{ZERO<RealT>};
        RealT sin_nlaf_{ZERO<RealT>};
        RealT cos_plar_{ZERO<RealT>};
        RealT sin_plar_{ZERO<RealT>};
        RealT cos_nlar_{ZERO<RealT>};
        RealT sin_nlar_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

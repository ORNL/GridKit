/**
 * @file Degov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DEGOV1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV1/Degov1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Degov1`.
      enum class Degov1InternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Control-box output state
        X2,    ///< \f$x_2\f$ Control-box rate state
        X3,    ///< \f$x_3\f$ Actuator lead-lag state
        X4,    ///< \f$x_4\f$ Actuator servo state
        TQ,    ///< \f$T_\mathrm{q}\f$ Engine torque (component base)
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Degov1`.
      enum class Degov1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Degov1CouplingTerms : size_t
      {
      };

      /**
       * @brief Woodward diesel governor model with a throttle or power droop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Degov1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Degov1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Degov1, Degov1Data>;

        static constexpr auto X1    = static_cast<size_t>(Degov1InternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(Degov1InternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(Degov1InternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(Degov1InternalVariables::X4);
        static constexpr auto TQ    = static_cast<size_t>(Degov1InternalVariables::TQ);
        static constexpr auto XE    = static_cast<size_t>(Degov1InternalVariables::XE);
        static constexpr auto PMECH = static_cast<size_t>(Degov1InternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(Degov1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Degov1ExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(Degov1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Degov1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = DEGOV1_MANIFEST;

        explicit Degov1(const ModelDataT& data);
        ~Degov1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        IdxT  DroopControl_{0};
        RealT T1_{static_cast<RealT>(0.01)};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(40.0)};
        RealT T4_{static_cast<RealT>(0.25)};
        RealT T5_{static_cast<RealT>(0.009)};
        RealT T6_{static_cast<RealT>(0.0384)};
        RealT Td_{ZERO<RealT>};
        RealT Tmax_{static_cast<RealT>(1.1)};
        RealT Tmin_{ZERO<RealT>};
        RealT Droop_{static_cast<RealT>(0.05)};
        RealT Te_{static_cast<RealT>(0.1)};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT lead_{ZERO<RealT>};
        RealT power_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

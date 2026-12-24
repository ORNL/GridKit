/**
 * @file Gastwdair.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GASTWDAIR governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWDAIR/GastwdairData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Gastwdair`.
      enum class GastwdairInternalVariables : size_t
      {
        XE,    ///< \f$x_\mathrm{e}\f$ Electrical power droop
        XV,    ///< \f$x_V\f$ Valve position (component base)
        WF,    ///< \f$W_f\f$ Fuel flow (component base)
        XRS,   ///< \f$x_\mathrm{rs}\f$ Radiation-shield temperature
        TEX,   ///< \f$T_\mathrm{ex}\f$ Measured exhaust temperature
        XTC,   ///< \f$x_T\f$ Temperature control state (component base)
        WF2,   ///< \f$w_{f2}\f$ Turbine fuel flow (component base)
        XI,    ///< \f$x_I\f$ Integral state (component base)
        XD,    ///< \f$x_D\f$ Derivative state
        VCE,   ///< \f$V_\mathrm{ce}\f$ Selected fuel demand (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Gastwdair`.
      enum class GastwdairExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference, deviation from synchronous speed
      };

      enum class GastwdairCouplingTerms : size_t
      {
      };

      /**
       * @brief Woodward gas turbine-governor model with a PID and an exhaust-temperature control corrected for air temperature.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gastwdair : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename GastwdairData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gastwdair, GastwdairData>;

        static constexpr auto XE    = static_cast<size_t>(GastwdairInternalVariables::XE);
        static constexpr auto XV    = static_cast<size_t>(GastwdairInternalVariables::XV);
        static constexpr auto WF    = static_cast<size_t>(GastwdairInternalVariables::WF);
        static constexpr auto XRS   = static_cast<size_t>(GastwdairInternalVariables::XRS);
        static constexpr auto TEX   = static_cast<size_t>(GastwdairInternalVariables::TEX);
        static constexpr auto XTC   = static_cast<size_t>(GastwdairInternalVariables::XTC);
        static constexpr auto WF2   = static_cast<size_t>(GastwdairInternalVariables::WF2);
        static constexpr auto XI    = static_cast<size_t>(GastwdairInternalVariables::XI);
        static constexpr auto XD    = static_cast<size_t>(GastwdairInternalVariables::XD);
        static constexpr auto VCE   = static_cast<size_t>(GastwdairInternalVariables::VCE);
        static constexpr auto PMECH = static_cast<size_t>(GastwdairInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(GastwdairExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(GastwdairExternalVariables::PELEC);
        static constexpr auto WREF  = static_cast<size_t>(GastwdairExternalVariables::WREF);

      public:
        static constexpr const auto& manifest = GASTWDAIR_MANIFEST;

        explicit Gastwdair(const ModelDataT& data);
        ~Gastwdair() override;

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
        RealT wref_{ZERO<RealT>};
        RealT Kdroop_{static_cast<RealT>(0.04)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{ONE<RealT>};
        RealT Kd_{ZERO<RealT>};
        RealT Etd_{ZERO<RealT>};
        RealT Tcd_{static_cast<RealT>(0.2)};
        RealT T_{ZERO<RealT>};
        RealT MaxLimit_{static_cast<RealT>(1.5)};
        RealT MinLimit_{static_cast<RealT>(-0.1)};
        RealT Ecr_{ZERO<RealT>};
        RealT K3_{static_cast<RealT>(0.77)};
        RealT A_{ONE<RealT>};
        RealT B_{static_cast<RealT>(0.05)};
        RealT C_{ONE<RealT>};
        RealT TauF_{static_cast<RealT>(0.4)};
        RealT Kf_{ZERO<RealT>};
        RealT K5_{static_cast<RealT>(0.2)};
        RealT K4_{static_cast<RealT>(0.8)};
        RealT T3_{static_cast<RealT>(15.0)};
        RealT T4_{static_cast<RealT>(2.5)};
        RealT TauT_{static_cast<RealT>(450.0)};
        RealT T5_{static_cast<RealT>(3.3)};
        RealT Af1_{static_cast<RealT>(700.0)};
        RealT Bf1_{static_cast<RealT>(550.0)};
        RealT Af2_{static_cast<RealT>(-0.3)};
        RealT Bf2_{static_cast<RealT>(1.3)};
        RealT Cf2_{static_cast<RealT>(0.5)};
        RealT Tr_{static_cast<RealT>(950.0)};
        RealT K6_{static_cast<RealT>(0.23)};
        RealT Tc_{static_cast<RealT>(950.0)};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT Cf1_{static_cast<RealT>(0.6)};
        RealT AirTemp_{static_cast<RealT>(59.0)};
        RealT AirTempNom_{static_cast<RealT>(59.0)};

        /// Derived from the parameters and the initial operating point
        RealT tair_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

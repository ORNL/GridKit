/**
 * @file Cstatt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CSTATT converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/CstattData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Cstatt`.
      enum class CstattInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First lead-lag state
        X2,  ///< \f$x_2\f$ Second lead-lag state
        E,   ///< \f$E\f$ Internal voltage
        IQ,  ///< \f$I_q\f$ Limited reactive current (component base)
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Cstatt`.
      enum class CstattExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        VR,
        VI,
      };

      enum class CstattCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Static condenser (STATCOM) model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Cstatt : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename CstattData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Cstatt, CstattData>;

        static constexpr auto X1   = static_cast<size_t>(CstattInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(CstattInternalVariables::X2);
        static constexpr auto E    = static_cast<size_t>(CstattInternalVariables::E);
        static constexpr auto IQ   = static_cast<size_t>(CstattInternalVariables::IQ);
        static constexpr auto Y_IR = static_cast<size_t>(CstattInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(CstattInternalVariables::II);
        static constexpr auto QBR  = static_cast<size_t>(CstattInternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(CstattExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(CstattExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(CstattExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(CstattExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(CstattCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(CstattCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = CSTATT_MANIFEST;

        explicit Cstatt(const ModelDataT& data);
        ~Cstatt() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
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
        void setDerivedParameters();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT T1_{static_cast<RealT>(0.1)};
        RealT T2_{static_cast<RealT>(0.1)};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT T4_{static_cast<RealT>(0.1)};
        RealT K_{static_cast<RealT>(25.0)};
        RealT DROOP_{static_cast<RealT>(0.03)};
        RealT Vmax_{static_cast<RealT>(999.0)};
        RealT Vmin_{static_cast<RealT>(-999.0)};
        RealT ICMAX_{static_cast<RealT>(1.25)};
        RealT ILMAX_{static_cast<RealT>(1.25)};
        RealT VCutOff_{static_cast<RealT>(0.2)};
        RealT Elimit_{static_cast<RealT>(1.2)};
        RealT Xt_{static_cast<RealT>(0.1)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

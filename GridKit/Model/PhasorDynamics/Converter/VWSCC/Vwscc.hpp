/**
 * @file Vwscc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the VWSCC converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/VwsccData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Vwscc`.
      enum class VwsccInternalVariables : size_t
      {
        X1,   ///< \f$x_1\f$ Voltage transducer state
        X2,   ///< \f$x_2\f$ First regulator state
        X3,   ///< \f$x_3\f$ Second regulator state
        BSVS, ///< \f$B_\mathrm{svs}\f$ Controlled susceptance (component base)
        BR,   ///< \f$B_R\f$ Regulator output (component base)
        IR,   ///< \f$I_r\f$ Terminal current, real component (system base)
        II,   ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,  ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Vwscc`.
      enum class VwsccExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        VR,
        VI,
      };

      enum class VwsccCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief WSCC static var device model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Vwscc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename VwsccData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Vwscc, VwsccData>;

        static constexpr auto X1   = static_cast<size_t>(VwsccInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(VwsccInternalVariables::X2);
        static constexpr auto X3   = static_cast<size_t>(VwsccInternalVariables::X3);
        static constexpr auto BSVS = static_cast<size_t>(VwsccInternalVariables::BSVS);
        static constexpr auto BR   = static_cast<size_t>(VwsccInternalVariables::BR);
        static constexpr auto Y_IR = static_cast<size_t>(VwsccInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(VwsccInternalVariables::II);
        static constexpr auto QBR  = static_cast<size_t>(VwsccInternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(VwsccExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(VwsccExternalVariables::VS);
        static constexpr auto VR   = static_cast<size_t>(VwsccExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(VwsccExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(VwsccCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(VwsccCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = VWSCC_MANIFEST;

        explicit Vwscc(const ModelDataT& data);
        ~Vwscc() override;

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
        RealT Ts1_{static_cast<RealT>(0.02)};
        RealT Vemax_{static_cast<RealT>(0.5)};
        RealT Ts2_{ZERO<RealT>};
        RealT Ts3_{static_cast<RealT>(3.55)};
        RealT a_{ONE<RealT>};
        RealT b_{ONE<RealT>};
        RealT Ts4_{static_cast<RealT>(0.05)};
        RealT Ts5_{static_cast<RealT>(0.05)};
        RealT Ksvs_{static_cast<RealT>(150.0)};
        RealT Ksd_{ZERO<RealT>};
        RealT Bmax_{ONE<RealT>};
        RealT Bpmax_{ONE<RealT>};
        RealT Bpmin_{static_cast<RealT>(-0.5)};
        RealT Bmin_{static_cast<RealT>(-0.5)};
        RealT Ts6_{static_cast<RealT>(0.03)};
        RealT Dv_{static_cast<RealT>(0.05)};
        RealT Xc_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Tdelay_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT dvhi_{ZERO<RealT>};
        RealT dvlo_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

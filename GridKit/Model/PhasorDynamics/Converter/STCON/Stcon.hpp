/**
 * @file Stcon.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STCON converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/StconData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Stcon`.
      enum class StconInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Voltage transducer state
        X2,    ///< \f$x_2\f$ Voltage regulator integrator
        UMAX,  ///< \f$U^{\max}\f$ Upper limit of the inverter voltage
        UMIN,  ///< \f$U^{\min}\f$ Lower limit of the inverter voltage
        ISENS, ///< \f$I_s\f$ Filtered current magnitude (component base)
        X6,    ///< \f$x_6\f$ Reactive-power control integrator
        VINT,  ///< \f$V_\mathrm{int}\f$ Inverter voltage
        IQ,    ///< \f$I_q\f$ Reactive current (component base)
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Stcon`.
      enum class StconExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Auxiliary voltage signal
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        VR,
        VI,
      };

      enum class StconCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Static synchronous condenser (STATCOM) model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stcon : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename StconData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stcon, StconData>;

        static constexpr auto X1    = static_cast<size_t>(StconInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(StconInternalVariables::X2);
        static constexpr auto UMAX  = static_cast<size_t>(StconInternalVariables::UMAX);
        static constexpr auto UMIN  = static_cast<size_t>(StconInternalVariables::UMIN);
        static constexpr auto ISENS = static_cast<size_t>(StconInternalVariables::ISENS);
        static constexpr auto X6    = static_cast<size_t>(StconInternalVariables::X6);
        static constexpr auto VINT  = static_cast<size_t>(StconInternalVariables::VINT);
        static constexpr auto IQ    = static_cast<size_t>(StconInternalVariables::IQ);
        static constexpr auto Y_IR  = static_cast<size_t>(StconInternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(StconInternalVariables::II);
        static constexpr auto QBR   = static_cast<size_t>(StconInternalVariables::QBR);

        static constexpr auto VREF = static_cast<size_t>(StconExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(StconExternalVariables::VS);
        static constexpr auto QREF = static_cast<size_t>(StconExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(StconExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(StconExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(StconCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(StconCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = STCON_MANIFEST;

        explicit Stcon(const ModelDataT& data);
        ~Stcon() override;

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
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.02)};
        RealT Tf_{static_cast<RealT>(0.01)};
        RealT Kp_{ZERO<RealT>};
        RealT Ki_{static_cast<RealT>(10.0)};
        RealT Xt_{static_cast<RealT>(0.1)};
        RealT Vmin_{static_cast<RealT>(0.8)};
        RealT Vmax_{static_cast<RealT>(1.2)};
        RealT Kil_{static_cast<RealT>(10.0)};
        RealT Imax_{ONE<RealT>};
        RealT Kqi_{ZERO<RealT>};
        RealT Imxeps_{static_cast<RealT>(0.05)};
        RealT vthresh_{static_cast<RealT>(0.5)};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

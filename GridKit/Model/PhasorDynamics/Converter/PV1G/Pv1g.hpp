/**
 * @file Pv1g.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PV1G converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PV1G/Pv1gData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Pv1g`.
      enum class Pv1gInternalVariables : size_t
      {
        IQ,  ///< \f$I_q\f$ Reactive-current state (component base)
        IP,  ///< \f$I_p\f$ Active-current state (component base)
        VM,  ///< \f$V_M\f$ Filtered terminal voltage
        IQX, ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage management (component base)
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Pv1g`.
      enum class Pv1gExternalVariables : size_t
      {
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on system base
        VR,
        VI,
      };

      enum class Pv1gCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Photovoltaic converter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pv1g : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Pv1gData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pv1g, Pv1gData>;

        static constexpr auto IQ   = static_cast<size_t>(Pv1gInternalVariables::IQ);
        static constexpr auto IP   = static_cast<size_t>(Pv1gInternalVariables::IP);
        static constexpr auto VM   = static_cast<size_t>(Pv1gInternalVariables::VM);
        static constexpr auto IQX  = static_cast<size_t>(Pv1gInternalVariables::IQX);
        static constexpr auto Y_IR = static_cast<size_t>(Pv1gInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Pv1gInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Pv1gInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Pv1gInternalVariables::QBR);

        static constexpr auto IPCMD = static_cast<size_t>(Pv1gExternalVariables::IPCMD);
        static constexpr auto IQCMD = static_cast<size_t>(Pv1gExternalVariables::IQCMD);
        static constexpr auto VR    = static_cast<size_t>(Pv1gExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Pv1gExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Pv1gCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Pv1gCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = PV1G_MANIFEST;

        explicit Pv1g(const ModelDataT& data);
        ~Pv1g() override;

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
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT iqcmd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  LVPLSW_{true};
        RealT rrpwr_{static_cast<RealT>(10.0)};
        RealT brkpt_{static_cast<RealT>(0.9)};
        RealT zerox_{static_cast<RealT>(0.4)};
        RealT LVPL1_{static_cast<RealT>(1.22)};
        RealT VLim_{static_cast<RealT>(1.2)};
        RealT LVPnt1_{static_cast<RealT>(0.8)};
        RealT LVPnt0_{static_cast<RealT>(0.4)};

        /// Derived from the parameters and the initial operating point
        RealT lvpl_on_{ZERO<RealT>};
        RealT KL_{ZERO<RealT>};
        RealT Tg_{ZERO<RealT>};
        RealT Tlim_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

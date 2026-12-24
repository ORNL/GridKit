/**
 * @file Gewtg.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GEWTG converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/GEWTG/GewtgData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Gewtg`.
      enum class GewtgInternalVariables : size_t
      {
        EQ,  ///< \f$E_q\f$ Internal voltage (component base)
        IP,  ///< \f$I_p\f$ Active-current state (component base)
        VM,  ///< \f$V_M\f$ Filtered terminal voltage
        IQX, ///< \f$I_q^\mathrm{extra}\f$ Reactive current absorbed by the high-voltage logic (component base)
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Gewtg`.
      enum class GewtgExternalVariables : size_t
      {
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command on system base
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command on system base
        VR,
        VI,
      };

      enum class GewtgCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief GE wind turbine generator and converter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Gewtg : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename GewtgData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Gewtg, GewtgData>;

        static constexpr auto EQ   = static_cast<size_t>(GewtgInternalVariables::EQ);
        static constexpr auto IP   = static_cast<size_t>(GewtgInternalVariables::IP);
        static constexpr auto VM   = static_cast<size_t>(GewtgInternalVariables::VM);
        static constexpr auto IQX  = static_cast<size_t>(GewtgInternalVariables::IQX);
        static constexpr auto Y_IR = static_cast<size_t>(GewtgInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(GewtgInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(GewtgInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(GewtgInternalVariables::QBR);

        static constexpr auto EQCMD = static_cast<size_t>(GewtgExternalVariables::EQCMD);
        static constexpr auto IQCMD = static_cast<size_t>(GewtgExternalVariables::IQCMD);
        static constexpr auto IPCMD = static_cast<size_t>(GewtgExternalVariables::IPCMD);
        static constexpr auto VR    = static_cast<size_t>(GewtgExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(GewtgExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(GewtgCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(GewtgCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = GEWTG_MANIFEST;

        explicit Gewtg(const ModelDataT& data);
        ~Gewtg() override;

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
        RealT eqcmd_{ZERO<RealT>};
        RealT iqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Lpp_{static_cast<RealT>(0.8)};
        bool  fcflg_{false};
        RealT rrpwr_{static_cast<RealT>(10.0)};
        RealT brkpt_{static_cast<RealT>(0.9)};
        RealT zerox_{static_cast<RealT>(0.5)};

        /// Derived from the parameters and the initial operating point
        RealT KL_{ZERO<RealT>};
        RealT fc_on_{ZERO<RealT>};
        RealT LVPL1_{ZERO<RealT>};
        RealT VLim_{ZERO<RealT>};
        RealT LVPnt0_{ZERO<RealT>};
        RealT LVPnt1_{ZERO<RealT>};
        RealT Tcmd_{ZERO<RealT>};
        RealT Tlim_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Exwtge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXWTGE electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EXWTGE/ExwtgeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Exwtge`.
      enum class ExwtgeInternalVariables : size_t
      {
        VQ,    ///< \f$V_Q\f$ Terminal voltage reference
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        XPV,   ///< \f$x_\mathrm{PV}\f$ Plant regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XIV,   ///< \f$x_\mathrm{IV}\f$ Plant regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive-power order (component base)
        PM,    ///< \f$P_M\f$ Filtered electrical power (component base)
        QF,    ///< \f$Q_\mathrm{f}\f$ Filtered reactive power of the droop (component base)
        QCMD,  ///< \f$Q_\mathrm{cmd}\f$ Limited reactive-power command (component base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External variables of a `Exwtge`.
      enum class ExwtgeExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        QELEC,  ///< \f$Q_\mathrm{e}\f$ Reactive power of the generator on system base
        VREF,   ///< \f$V_\mathrm{ref}\f$ Plant voltage reference
        QREF,   ///< \f$Q_\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF, ///< \f$\phi_\mathrm{ref}\f$ Power-factor angle reference
        QEXT,   ///< \f$Q_\mathrm{ext}\f$ Reactive-power order of a separate plant controller on system base
        PORD,   ///< \f$P_\mathrm{ord}\f$ Active-power order on system base
        VR,
        VI,
      };

      enum class ExwtgeCouplingTerms : size_t
      {
      };

      /**
       * @brief Electrical control model of GE doubly fed wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exwtge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename ExwtgeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exwtge, ExwtgeData>;

        static constexpr auto VQ    = static_cast<size_t>(ExwtgeInternalVariables::VQ);
        static constexpr auto EQCMD = static_cast<size_t>(ExwtgeInternalVariables::EQCMD);
        static constexpr auto XPV   = static_cast<size_t>(ExwtgeInternalVariables::XPV);
        static constexpr auto VM    = static_cast<size_t>(ExwtgeInternalVariables::VM);
        static constexpr auto XIV   = static_cast<size_t>(ExwtgeInternalVariables::XIV);
        static constexpr auto QORD  = static_cast<size_t>(ExwtgeInternalVariables::QORD);
        static constexpr auto PM    = static_cast<size_t>(ExwtgeInternalVariables::PM);
        static constexpr auto QF    = static_cast<size_t>(ExwtgeInternalVariables::QF);
        static constexpr auto QCMD  = static_cast<size_t>(ExwtgeInternalVariables::QCMD);
        static constexpr auto IPCMD = static_cast<size_t>(ExwtgeInternalVariables::IPCMD);

        static constexpr auto PELEC  = static_cast<size_t>(ExwtgeExternalVariables::PELEC);
        static constexpr auto QELEC  = static_cast<size_t>(ExwtgeExternalVariables::QELEC);
        static constexpr auto VREF   = static_cast<size_t>(ExwtgeExternalVariables::VREF);
        static constexpr auto QREF   = static_cast<size_t>(ExwtgeExternalVariables::QREF);
        static constexpr auto PFAREF = static_cast<size_t>(ExwtgeExternalVariables::PFAREF);
        static constexpr auto QEXT   = static_cast<size_t>(ExwtgeExternalVariables::QEXT);
        static constexpr auto PORD   = static_cast<size_t>(ExwtgeExternalVariables::PORD);
        static constexpr auto VR     = static_cast<size_t>(ExwtgeExternalVariables::VR);
        static constexpr auto VI     = static_cast<size_t>(ExwtgeExternalVariables::VI);

      public:
        static constexpr const auto& manifest = EXWTGE_MANIFEST;

        explicit Exwtge(const ModelDataT& data);
        ~Exwtge() override;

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

        RealT eqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT qelec_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT qext_{ZERO<RealT>};
        RealT pord_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  varflg_{1};
        RealT Kqi_{static_cast<RealT>(0.1)};
        RealT Kvi_{static_cast<RealT>(40.0)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Qmax_{static_cast<RealT>(0.436)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT XIqmax_{static_cast<RealT>(0.4)};
        RealT XIqmin_{static_cast<RealT>(-0.5)};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Tc_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        bool  pfaflg_{false};
        RealT Fn_{ONE<RealT>};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Ipmax_{static_cast<RealT>(1.1)};
        RealT Kqd_{ZERO<RealT>};
        RealT Tlpqd_{static_cast<RealT>(5.0)};
        RealT VerMn_{static_cast<RealT>(-0.1)};
        RealT VerMx_{static_cast<RealT>(0.1)};
        RealT Vfrz_{static_cast<RealT>(0.7)};

        /// Derived from the parameters and the initial operating point
        RealT plant_on_{ZERO<RealT>};
        RealT ext_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT qset_on_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Ewtgfc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EWTGFC electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/EWTGFC/EwtgfcData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Ewtgfc`.
      enum class EwtgfcInternalVariables : size_t
      {
        VQ,    ///< \f$V_Q\f$ Terminal voltage reference
        IQ,    ///< \f$I_q\f$ Terminal voltage control integrator (component base)
        XPV,   ///< \f$x_\mathrm{PV}\f$ Plant regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XIV,   ///< \f$x_\mathrm{IV}\f$ Plant regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive-power order (component base)
        PM,    ///< \f$P_M\f$ Filtered electrical power (component base)
        QF,    ///< \f$Q_\mathrm{f}\f$ Filtered reactive power of the droop (component base)
        EDBR,  ///< \f$E_\mathrm{dbr}\f$ Energy of the dynamic braking resistor (component base)
        PDBR,  ///< \f$P_\mathrm{dbr}\f$ Power of the dynamic braking resistor (system base)
        QCMD,  ///< \f$Q_\mathrm{cmd}\f$ Limited reactive-power command (component base)
        ICIRC, ///< \f$I_\mathrm{circ}\f$ Current left on the current circle (component base)
        IQMAX, ///< \f$I_q^{\max}\f$ Reactive-current limit (component base)
        IPMAX, ///< \f$I_p^{\max}\f$ Active-current limit (component base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (system base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External variables of a `Ewtgfc`.
      enum class EwtgfcExternalVariables : size_t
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

      enum class EwtgfcCouplingTerms : size_t
      {
      };

      /**
       * @brief Electrical control model of GE full-converter wind turbines.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ewtgfc : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename EwtgfcData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ewtgfc, EwtgfcData>;

        static constexpr auto VQ    = static_cast<size_t>(EwtgfcInternalVariables::VQ);
        static constexpr auto IQ    = static_cast<size_t>(EwtgfcInternalVariables::IQ);
        static constexpr auto XPV   = static_cast<size_t>(EwtgfcInternalVariables::XPV);
        static constexpr auto VM    = static_cast<size_t>(EwtgfcInternalVariables::VM);
        static constexpr auto XIV   = static_cast<size_t>(EwtgfcInternalVariables::XIV);
        static constexpr auto QORD  = static_cast<size_t>(EwtgfcInternalVariables::QORD);
        static constexpr auto PM    = static_cast<size_t>(EwtgfcInternalVariables::PM);
        static constexpr auto QF    = static_cast<size_t>(EwtgfcInternalVariables::QF);
        static constexpr auto EDBR  = static_cast<size_t>(EwtgfcInternalVariables::EDBR);
        static constexpr auto PDBR  = static_cast<size_t>(EwtgfcInternalVariables::PDBR);
        static constexpr auto QCMD  = static_cast<size_t>(EwtgfcInternalVariables::QCMD);
        static constexpr auto ICIRC = static_cast<size_t>(EwtgfcInternalVariables::ICIRC);
        static constexpr auto IQMAX = static_cast<size_t>(EwtgfcInternalVariables::IQMAX);
        static constexpr auto IPMAX = static_cast<size_t>(EwtgfcInternalVariables::IPMAX);
        static constexpr auto IQCMD = static_cast<size_t>(EwtgfcInternalVariables::IQCMD);
        static constexpr auto IPCMD = static_cast<size_t>(EwtgfcInternalVariables::IPCMD);

        static constexpr auto PELEC  = static_cast<size_t>(EwtgfcExternalVariables::PELEC);
        static constexpr auto QELEC  = static_cast<size_t>(EwtgfcExternalVariables::QELEC);
        static constexpr auto VREF   = static_cast<size_t>(EwtgfcExternalVariables::VREF);
        static constexpr auto QREF   = static_cast<size_t>(EwtgfcExternalVariables::QREF);
        static constexpr auto PFAREF = static_cast<size_t>(EwtgfcExternalVariables::PFAREF);
        static constexpr auto QEXT   = static_cast<size_t>(EwtgfcExternalVariables::QEXT);
        static constexpr auto PORD   = static_cast<size_t>(EwtgfcExternalVariables::PORD);
        static constexpr auto VR     = static_cast<size_t>(EwtgfcExternalVariables::VR);
        static constexpr auto VI     = static_cast<size_t>(EwtgfcExternalVariables::VI);

      public:
        static constexpr const auto& manifest = EWTGFC_MANIFEST;

        explicit Ewtgfc(const ModelDataT& data);
        ~Ewtgfc() override;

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

        RealT iqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT pdbr_{ZERO<RealT>};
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
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Tc_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        bool  pfaflg_{false};
        RealT Fn_{ONE<RealT>};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Iphl_{static_cast<RealT>(1.11)};
        RealT Iqhl_{static_cast<RealT>(1.11)};
        bool  Pqflag_{false};
        RealT Kdbr_{static_cast<RealT>(10.0)};
        RealT Ebst_{static_cast<RealT>(0.2)};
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
        RealT pq_on_{ZERO<RealT>};
        RealT ImaxTD_{ZERO<RealT>};
        RealT Viqlim_{ZERO<RealT>};
        RealT Erest_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

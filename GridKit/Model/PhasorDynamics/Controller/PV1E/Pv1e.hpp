/**
 * @file Pv1e.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PV1E electrical control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/PV1E/Pv1eData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Pv1e`.
      enum class Pv1eInternalVariables : size_t
      {
        VQ,    ///< \f$V_\mathrm{ref}\f$ Voltage reference of the reactive-power control
        IQ,    ///< \f$I_q\f$ Reactive-current integrator (component base)
        XP,    ///< \f$x_P\f$ Regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XI,    ///< \f$x_I\f$ Regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive-power order (component base)
        PM,    ///< \f$P_M\f$ Filtered active power (component base)
        VQD,   ///< \f$V_\mathrm{qd}\f$ Reactive-power droop
        VERR,  ///< \f$e_V\f$ Limited voltage error
        QCMD,  ///< \f$Q^\mathrm{cmd}\f$ Reactive-power command (component base)
        IREM,  ///< \f$I_\mathrm{rem}\f$ Remaining current on the other axis (component base)
        IQMX,  ///< \f$I_q^{\max}\f$ Maximum reactive current (component base)
        IPMX,  ///< \f$I_p^{\max}\f$ Maximum active current (component base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
        IQCMD, ///< \f$I_q^\mathrm{cmd}\f$ Reactive-current command (system base)
      };

      /// External variables of a `Pv1e`.
      enum class Pv1eExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Active power of the converter on system base
        QGEN,   ///< \f$Q^\mathrm{gen}\f$ Reactive power of the converter on system base
        VREF,   ///< \f$V_\mathrm{rfq}\f$ Plant voltage reference
        QREF,   ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        PFAREF, ///< \f$\phi^\mathrm{ref}\f$ Power-factor angle reference
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        VR,
        VI,
      };

      enum class Pv1eCouplingTerms : size_t
      {
      };

      /**
       * @brief Photovoltaic converter electrical-control model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pv1e : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Pv1eData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pv1e, Pv1eData>;

        static constexpr auto VQ    = static_cast<size_t>(Pv1eInternalVariables::VQ);
        static constexpr auto IQ    = static_cast<size_t>(Pv1eInternalVariables::IQ);
        static constexpr auto XP    = static_cast<size_t>(Pv1eInternalVariables::XP);
        static constexpr auto VM    = static_cast<size_t>(Pv1eInternalVariables::VM);
        static constexpr auto XI    = static_cast<size_t>(Pv1eInternalVariables::XI);
        static constexpr auto QORD  = static_cast<size_t>(Pv1eInternalVariables::QORD);
        static constexpr auto PM    = static_cast<size_t>(Pv1eInternalVariables::PM);
        static constexpr auto VQD   = static_cast<size_t>(Pv1eInternalVariables::VQD);
        static constexpr auto VERR  = static_cast<size_t>(Pv1eInternalVariables::VERR);
        static constexpr auto QCMD  = static_cast<size_t>(Pv1eInternalVariables::QCMD);
        static constexpr auto IREM  = static_cast<size_t>(Pv1eInternalVariables::IREM);
        static constexpr auto IQMX  = static_cast<size_t>(Pv1eInternalVariables::IQMX);
        static constexpr auto IPMX  = static_cast<size_t>(Pv1eInternalVariables::IPMX);
        static constexpr auto IPCMD = static_cast<size_t>(Pv1eInternalVariables::IPCMD);
        static constexpr auto IQCMD = static_cast<size_t>(Pv1eInternalVariables::IQCMD);

        static constexpr auto PELEC  = static_cast<size_t>(Pv1eExternalVariables::PELEC);
        static constexpr auto QGEN   = static_cast<size_t>(Pv1eExternalVariables::QGEN);
        static constexpr auto VREF   = static_cast<size_t>(Pv1eExternalVariables::VREF);
        static constexpr auto QREF   = static_cast<size_t>(Pv1eExternalVariables::QREF);
        static constexpr auto PFAREF = static_cast<size_t>(Pv1eExternalVariables::PFAREF);
        static constexpr auto PREF   = static_cast<size_t>(Pv1eExternalVariables::PREF);
        static constexpr auto VR     = static_cast<size_t>(Pv1eExternalVariables::VR);
        static constexpr auto VI     = static_cast<size_t>(Pv1eExternalVariables::VI);

      public:
        static constexpr const auto& manifest = PV1E_MANIFEST;

        explicit Pv1e(const ModelDataT& data);
        ~Pv1e() override;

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

        RealT ipcmd_{ZERO<RealT>};
        RealT iqcmd_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT qgen_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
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
        RealT Tpwr_{static_cast<RealT>(0.05)};
        RealT Iphl_{static_cast<RealT>(1.11)};
        RealT Iqhl_{static_cast<RealT>(1.11)};
        bool  Pqflag_{false};
        RealT Kqd_{ZERO<RealT>};
        RealT Tlpqd_{static_cast<RealT>(5.0)};
        RealT VerMn_{static_cast<RealT>(-0.1)};
        RealT VerMx_{static_cast<RealT>(0.1)};
        RealT Vfrz_{static_cast<RealT>(0.7)};
        RealT ImaxTD_{static_cast<RealT>(1.7)};
        RealT Viqlim_{static_cast<RealT>(1.6)};

        /// Derived from the parameters and the initial operating point
        RealT var_on_{ZERO<RealT>};
        RealT pfa_on_{ZERO<RealT>};
        RealT qref_on_{ZERO<RealT>};
        RealT pprio_{ZERO<RealT>};
        RealT Iqlim_{ZERO<RealT>};
        RealT Iplim_{ZERO<RealT>};
        RealT Vtmin_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

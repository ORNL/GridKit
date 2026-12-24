/**
 * @file Wt3e1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT3E1 electrical-control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT3E1/Wt3e1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Wt3e1`.
      enum class Wt3e1InternalVariables : size_t
      {
        VQ,    ///< \f$V_Q\f$ Terminal voltage reference
        EQ,    ///< \f$E_q\f$ Terminal voltage control integrator
        XPV,   ///< \f$x_\mathrm{PV}\f$ Voltage regulator proportional path (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        XIV,   ///< \f$x_\mathrm{IV}\f$ Voltage regulator integrator (component base)
        QORD,  ///< \f$Q_\mathrm{ord}\f$ Plant reactive power order (component base)
        PM,    ///< \f$P_M\f$ Filtered electrical power (component base)
        WREF,  ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        XT,    ///< \f$x_T\f$ Torque regulator integrator
        PO,    ///< \f$P_\mathrm{o}\f$ Active-power order state
        QCMD,  ///< \f$Q_\mathrm{cmd}\f$ Limited reactive power command (component base)
        EQCMD, ///< \f$E_q^\mathrm{cmd}\f$ Internal voltage command
        PORD,  ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
        IPCMD, ///< \f$I_p^\mathrm{cmd}\f$ Active-current command (system base)
      };

      /// External variables of a `Wt3e1`.
      enum class Wt3e1ExternalVariables : size_t
      {
        PELEC,  ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        QELEC,  ///< \f$Q_\mathrm{e}\f$ Reactive power of the generator on system base
        OMEGAG, ///< \f$\omega_g\f$ Generator speed, absolute per unit
        VREF,   ///< \f$V_\mathrm{ref}\f$ Plant voltage reference
        QREF,   ///< \f$Q_\mathrm{ref}\f$ Reactive power reference on system base
        PFAREF, ///< \f$\phi_\mathrm{ref}\f$ Power factor angle reference
        VR,
        VI,
      };

      enum class Wt3e1CouplingTerms : size_t
      {
      };

      /**
       * @brief Type 3 wind-turbine electrical controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt3e1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt3e1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt3e1, Wt3e1Data>;

        static constexpr auto VQ    = static_cast<size_t>(Wt3e1InternalVariables::VQ);
        static constexpr auto EQ    = static_cast<size_t>(Wt3e1InternalVariables::EQ);
        static constexpr auto XPV   = static_cast<size_t>(Wt3e1InternalVariables::XPV);
        static constexpr auto VM    = static_cast<size_t>(Wt3e1InternalVariables::VM);
        static constexpr auto XIV   = static_cast<size_t>(Wt3e1InternalVariables::XIV);
        static constexpr auto QORD  = static_cast<size_t>(Wt3e1InternalVariables::QORD);
        static constexpr auto PM    = static_cast<size_t>(Wt3e1InternalVariables::PM);
        static constexpr auto WREF  = static_cast<size_t>(Wt3e1InternalVariables::WREF);
        static constexpr auto XT    = static_cast<size_t>(Wt3e1InternalVariables::XT);
        static constexpr auto PO    = static_cast<size_t>(Wt3e1InternalVariables::PO);
        static constexpr auto QCMD  = static_cast<size_t>(Wt3e1InternalVariables::QCMD);
        static constexpr auto EQCMD = static_cast<size_t>(Wt3e1InternalVariables::EQCMD);
        static constexpr auto PORD  = static_cast<size_t>(Wt3e1InternalVariables::PORD);
        static constexpr auto IPCMD = static_cast<size_t>(Wt3e1InternalVariables::IPCMD);

        static constexpr auto PELEC  = static_cast<size_t>(Wt3e1ExternalVariables::PELEC);
        static constexpr auto QELEC  = static_cast<size_t>(Wt3e1ExternalVariables::QELEC);
        static constexpr auto OMEGAG = static_cast<size_t>(Wt3e1ExternalVariables::OMEGAG);
        static constexpr auto VREF   = static_cast<size_t>(Wt3e1ExternalVariables::VREF);
        static constexpr auto QREF   = static_cast<size_t>(Wt3e1ExternalVariables::QREF);
        static constexpr auto PFAREF = static_cast<size_t>(Wt3e1ExternalVariables::PFAREF);
        static constexpr auto VR     = static_cast<size_t>(Wt3e1ExternalVariables::VR);
        static constexpr auto VI     = static_cast<size_t>(Wt3e1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = WT3E1_MANIFEST;

        explicit Wt3e1(const ModelDataT& data);
        ~Wt3e1() override;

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

        /// Speed reference of the power-speed curve.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT power) const;

        RealT eqcmd_{ZERO<RealT>};
        RealT ipcmd_{ZERO<RealT>};
        RealT pord_{ZERO<RealT>};
        RealT wref_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT qelec_{ZERO<RealT>};
        RealT speedg_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pfaref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Prated_{ZERO<RealT>};
        IdxT  varflg_{1};
        IdxT  vltflg_{1};
        RealT Tfv_{static_cast<RealT>(0.15)};
        RealT Kpv_{static_cast<RealT>(18.0)};
        RealT Kiv_{static_cast<RealT>(5.0)};
        RealT Tfp_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(3.0)};
        RealT Kip_{static_cast<RealT>(0.6)};
        RealT Pmax_{static_cast<RealT>(1.12)};
        RealT Pmin_{static_cast<RealT>(0.1)};
        RealT Qmax_{static_cast<RealT>(0.296)};
        RealT Qmin_{static_cast<RealT>(-0.436)};
        RealT Ipmax_{static_cast<RealT>(1.1)};
        RealT Tr_{static_cast<RealT>(0.05)};
        RealT RPMax_{static_cast<RealT>(0.45)};
        RealT RPMin_{static_cast<RealT>(-0.45)};
        RealT Tpwr_{static_cast<RealT>(5.0)};
        RealT Kqi_{static_cast<RealT>(0.05)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Vmax_{static_cast<RealT>(1.2)};
        RealT Kqv_{static_cast<RealT>(40.0)};
        RealT XIqmin_{static_cast<RealT>(-0.5)};
        RealT XIqmax_{static_cast<RealT>(0.4)};
        RealT Tv_{static_cast<RealT>(0.05)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Fn_{ONE<RealT>};
        RealT Wpmin_{static_cast<RealT>(0.69)};
        RealT WP20_{static_cast<RealT>(0.78)};
        RealT WP40_{static_cast<RealT>(0.98)};
        RealT WP60_{static_cast<RealT>(1.12)};
        RealT PWP_{static_cast<RealT>(0.74)};
        RealT WP100_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT rating_{ZERO<RealT>};
        RealT qset_on_{ZERO<RealT>};
        RealT plant_on_{ZERO<RealT>};
        RealT pf_on_{ZERO<RealT>};
        RealT volt_on_{ZERO<RealT>};
        RealT offset_on_{ZERO<RealT>};
        RealT P20_{ZERO<RealT>};
        RealT P40_{ZERO<RealT>};
        RealT P60_{ZERO<RealT>};
        RealT Vdiv_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Repcgfmc1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REPCGFMC1 plant control model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCGFMC1/Repcgfmc1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /// Internal variables of a `Repcgfmc1`.
      enum class Repcgfmc1InternalVariables : size_t
      {
        VGFM,    ///< \f$V_\mathrm{GFM}^\mathrm{ref}\f$ Voltage reference of the grid-forming branch
        WGFM,    ///< \f$\omega_\mathrm{GFM}^\mathrm{ref}\f$ Frequency reference of the grid-forming branch
        PGFL,    ///< \f$P_\mathrm{GFL}^\mathrm{cmd}\f$ Active-power command of the grid-following branch (system base)
        QGFL,    ///< \f$Q_\mathrm{GFL}^\mathrm{cmd}\f$ Reactive-power command of the grid-following branch (system base)
        XIP,     ///< \f$x_\mathrm{ip}\f$ Active-power integrator (component base)
        XIQ,     ///< \f$x_\mathrm{iq}\f$ Reactive-power integrator (component base)
        XIV,     ///< \f$x_\mathrm{ivc}\f$ Site voltage control integrator (component base)
        XPV,     ///< \f$x_\mathrm{pvc}\f$ Site voltage control proportional path (component base)
        VLOC,    ///< \f$V_\mathrm{lag}\f$ Delayed inverter voltage
        VIM,     ///< \f$V_\mathrm{inv}^\mathrm{meas}\f$ Filtered inverter voltage
        VSITE,   ///< \f$V_\mathrm{site}^\mathrm{meas}\f$ Filtered site voltage
        FMEAS,   ///< \f$f^\mathrm{meas}\f$ Filtered frequency
        PMEAS,   ///< \f$P^\mathrm{meas}\f$ Filtered site active power (component base)
        QMEAS,   ///< \f$Q^\mathrm{meas}\f$ Filtered site reactive power (component base)
        PTARGET, ///< \f$P_\mathrm{target}\f$ Site active-power target (component base)
        QTARGET, ///< \f$Q_\mathrm{target}\f$ Site reactive-power target (component base)
      };

      /// External variables of a `Repcgfmc1`.
      enum class Repcgfmc1ExternalVariables : size_t
      {
        PMW,     ///< \f$P\f$ Branch active power on system base
        QMV,     ///< \f$Q\f$ Branch reactive power on system base
        FREQ,    ///< \f$f\f$ Bus frequency
        VINV,    ///< \f$V_\mathrm{inv}\f$ Terminal voltage magnitude of the inverter
        PAUX,    ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
        QAUX,    ///< \f$Q^\mathrm{aux}\f$ Auxiliary reactive-power signal on system base
        VREF,    ///< \f$V_\mathrm{site}^\mathrm{ref}\f$ Site voltage reference
        QREF,    ///< \f$Q_\mathrm{site}^\mathrm{ref}\f$ Site reactive-power reference on system base
        PREF,    ///< \f$P_\mathrm{site}^\mathrm{ref}\f$ Site active-power reference on system base
        FREQREF, ///< \f$f_\mathrm{site}^\mathrm{ref}\f$ Site frequency reference
        VR,
        VI,
      };

      enum class Repcgfmc1CouplingTerms : size_t
      {
      };

      /**
       * @brief Plant control model for hybrid grid-forming and grid-following inverters.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Repcgfmc1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Repcgfmc1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Repcgfmc1, Repcgfmc1Data>;

        static constexpr auto VGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::VGFM);
        static constexpr auto WGFM    = static_cast<size_t>(Repcgfmc1InternalVariables::WGFM);
        static constexpr auto PGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::PGFL);
        static constexpr auto QGFL    = static_cast<size_t>(Repcgfmc1InternalVariables::QGFL);
        static constexpr auto XIP     = static_cast<size_t>(Repcgfmc1InternalVariables::XIP);
        static constexpr auto XIQ     = static_cast<size_t>(Repcgfmc1InternalVariables::XIQ);
        static constexpr auto XIV     = static_cast<size_t>(Repcgfmc1InternalVariables::XIV);
        static constexpr auto XPV     = static_cast<size_t>(Repcgfmc1InternalVariables::XPV);
        static constexpr auto VLOC    = static_cast<size_t>(Repcgfmc1InternalVariables::VLOC);
        static constexpr auto VIM     = static_cast<size_t>(Repcgfmc1InternalVariables::VIM);
        static constexpr auto VSITE   = static_cast<size_t>(Repcgfmc1InternalVariables::VSITE);
        static constexpr auto FMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::FMEAS);
        static constexpr auto PMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::PMEAS);
        static constexpr auto QMEAS   = static_cast<size_t>(Repcgfmc1InternalVariables::QMEAS);
        static constexpr auto PTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::PTARGET);
        static constexpr auto QTARGET = static_cast<size_t>(Repcgfmc1InternalVariables::QTARGET);

        static constexpr auto PMW     = static_cast<size_t>(Repcgfmc1ExternalVariables::PMW);
        static constexpr auto QMV     = static_cast<size_t>(Repcgfmc1ExternalVariables::QMV);
        static constexpr auto FREQ    = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQ);
        static constexpr auto VINV    = static_cast<size_t>(Repcgfmc1ExternalVariables::VINV);
        static constexpr auto PAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::PAUX);
        static constexpr auto QAUX    = static_cast<size_t>(Repcgfmc1ExternalVariables::QAUX);
        static constexpr auto VREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::VREF);
        static constexpr auto QREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::QREF);
        static constexpr auto PREF    = static_cast<size_t>(Repcgfmc1ExternalVariables::PREF);
        static constexpr auto FREQREF = static_cast<size_t>(Repcgfmc1ExternalVariables::FREQREF);
        static constexpr auto VR      = static_cast<size_t>(Repcgfmc1ExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(Repcgfmc1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = REPCGFMC1_MANIFEST;

        explicit Repcgfmc1(const ModelDataT& data);
        ~Repcgfmc1() override;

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

        RealT vrefgfm_{ZERO<RealT>};
        RealT wrefgfm_{ZERO<RealT>};
        RealT pcmdgfl_{ZERO<RealT>};
        RealT qcmdgfl_{ZERO<RealT>};
        RealT p_{ZERO<RealT>};
        RealT q_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vinv_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT qaux_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT freqref_{ZERO<RealT>};
        bool  VFlag_{true};
        bool  VrefFlag_{true};
        bool  FFRFlag_{false};
        RealT FRmax_{static_cast<RealT>(99.0)};
        RealT FRmin_{static_cast<RealT>(-99.0)};
        RealT Tfrq_{static_cast<RealT>(0.05)};
        RealT Vfth_{static_cast<RealT>(0.5)};
        RealT Frefmax_{static_cast<RealT>(1.05)};
        RealT Frefmin_{static_cast<RealT>(0.95)};
        RealT Tfref_{static_cast<RealT>(0.1)};
        RealT TVmeas_{static_cast<RealT>(0.02)};
        RealT TVlag_{static_cast<RealT>(0.05)};
        RealT Rloss_{ZERO<RealT>};
        RealT Xloss_{ZERO<RealT>};
        RealT Vrefmax_{static_cast<RealT>(1.1)};
        RealT Vrefmin_{static_cast<RealT>(0.9)};
        RealT TVref_{static_cast<RealT>(0.1)};
        RealT dbfL1_{static_cast<RealT>(-0.0006)};
        RealT dbfH1_{static_cast<RealT>(0.0006)};
        RealT Ddn_{static_cast<RealT>(20.0)};
        RealT Dup_{static_cast<RealT>(20.0)};
        RealT Pfreqmax_{ONE<RealT>};
        RealT Pfreqmin_{static_cast<RealT>(-1.0)};
        RealT Prefmax_{ONE<RealT>};
        RealT Prefmin_{static_cast<RealT>(-1.0)};
        RealT TPmeas_{static_cast<RealT>(0.05)};
        RealT Kip_{static_cast<RealT>(0.5)};
        RealT PerrRmax_{ONE<RealT>};
        RealT PerrRmin_{static_cast<RealT>(-1.0)};
        RealT Perrmax_{static_cast<RealT>(0.2)};
        RealT Perrmin_{static_cast<RealT>(-0.2)};
        RealT TPlag_{static_cast<RealT>(0.05)};
        RealT Qrefmax_{static_cast<RealT>(0.436)};
        RealT Qrefmin_{static_cast<RealT>(-0.436)};
        RealT TQmeas_{static_cast<RealT>(0.05)};
        RealT Kiq_{static_cast<RealT>(0.5)};
        RealT QerrRmax_{ONE<RealT>};
        RealT QerrRmin_{static_cast<RealT>(-1.0)};
        RealT Qerrmax_{static_cast<RealT>(0.2)};
        RealT Qerrmin_{static_cast<RealT>(-0.2)};
        RealT TQlag_{static_cast<RealT>(0.05)};
        RealT Verrmax_{static_cast<RealT>(0.1)};
        RealT Verrmin_{static_cast<RealT>(-0.1)};
        RealT dbVSL1_{ZERO<RealT>};
        RealT dbVSH1_{ZERO<RealT>};
        RealT Kpvc_{ONE<RealT>};
        RealT Kivc_{static_cast<RealT>(0.5)};
        RealT Qvcmax_{static_cast<RealT>(0.436)};
        RealT Qvcmin_{static_cast<RealT>(-0.436)};
        RealT Tvc_{static_cast<RealT>(0.05)};
        RealT MVABase_{static_cast<RealT>(100.0)};

        /// Derived from the parameters and the initial operating point
        RealT v_on_{ZERO<RealT>};
        RealT vref_on_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};
        RealT Rl_{ZERO<RealT>};
        RealT Xl_{ZERO<RealT>};
        RealT DVerr_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Regfmb1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REGFMB1 converter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGFMB1/Regfmb1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Regfmb1`.
      enum class Regfmb1InternalVariables : size_t
      {
        DIT,   ///< \f$\delta_\mathrm{IT}\f$ Internal voltage angle relative to the PLL
        XE,    ///< \f$x_E\f$ Voltage-controller integrator
        XD,    ///< \f$x_D\f$ Transient damping washout state
        OMEGA, ///< \f$\omega\f$ Internal frequency deviation
        PD,    ///< \f$P_D\f$ Power-frequency droop (component base)
        VM,    ///< \f$V_M\f$ Filtered terminal voltage
        PM,    ///< \f$P_M\f$ Filtered active power (component base)
        QM,    ///< \f$Q_M\f$ Filtered reactive power (component base)
        IDM,   ///< \f$I_{dM}\f$ Filtered active current (component base)
        IQM,   ///< \f$I_{qM}\f$ Filtered reactive current (component base)
        DHI,   ///< \f$\delta_\mathrm{IT}^{\max}\f$ Maximum angle
        DLO,   ///< \f$\delta_\mathrm{IT}^{\min}\f$ Minimum angle
        XPLL,  ///< \f$x_\mathrm{PLL}\f$ PLL integrator
        DPLL,  ///< \f$\delta_\mathrm{PLL}\f$ PLL angle
        OMPLL, ///< \f$\omega_\mathrm{PLL}\f$ PLL frequency deviation
        IREM,  ///< \f$I_\mathrm{rem}\f$ Remaining current on the other axis (component base)
        EMIN,  ///< \f$E^{\min}\f$ Minimum internal voltage
        EMAX,  ///< \f$E^{\max}\f$ Maximum internal voltage
        E,     ///< \f$E\f$ Internal voltage magnitude
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Regfmb1`.
      enum class Regfmb1ExternalVariables : size_t
      {
        WREF, ///< \f$\omega_\mathrm{ref}\f$ Frequency reference, absolute per unit
        PREF, ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        QREF, ///< \f$Q^\mathrm{ref}\f$ Reactive-power reference on system base
        VR,
        VI,
      };

      enum class Regfmb1CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Virtual-synchronous-machine grid-forming inverter model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Regfmb1 : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Regfmb1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Regfmb1, Regfmb1Data>;

        static constexpr auto DIT   = static_cast<size_t>(Regfmb1InternalVariables::DIT);
        static constexpr auto XE    = static_cast<size_t>(Regfmb1InternalVariables::XE);
        static constexpr auto XD    = static_cast<size_t>(Regfmb1InternalVariables::XD);
        static constexpr auto OMEGA = static_cast<size_t>(Regfmb1InternalVariables::OMEGA);
        static constexpr auto PD    = static_cast<size_t>(Regfmb1InternalVariables::PD);
        static constexpr auto VM    = static_cast<size_t>(Regfmb1InternalVariables::VM);
        static constexpr auto PM    = static_cast<size_t>(Regfmb1InternalVariables::PM);
        static constexpr auto QM    = static_cast<size_t>(Regfmb1InternalVariables::QM);
        static constexpr auto IDM   = static_cast<size_t>(Regfmb1InternalVariables::IDM);
        static constexpr auto IQM   = static_cast<size_t>(Regfmb1InternalVariables::IQM);
        static constexpr auto DHI   = static_cast<size_t>(Regfmb1InternalVariables::DHI);
        static constexpr auto DLO   = static_cast<size_t>(Regfmb1InternalVariables::DLO);
        static constexpr auto XPLL  = static_cast<size_t>(Regfmb1InternalVariables::XPLL);
        static constexpr auto DPLL  = static_cast<size_t>(Regfmb1InternalVariables::DPLL);
        static constexpr auto OMPLL = static_cast<size_t>(Regfmb1InternalVariables::OMPLL);
        static constexpr auto IREM  = static_cast<size_t>(Regfmb1InternalVariables::IREM);
        static constexpr auto EMIN  = static_cast<size_t>(Regfmb1InternalVariables::EMIN);
        static constexpr auto EMAX  = static_cast<size_t>(Regfmb1InternalVariables::EMAX);
        static constexpr auto E     = static_cast<size_t>(Regfmb1InternalVariables::E);
        static constexpr auto Y_IR  = static_cast<size_t>(Regfmb1InternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(Regfmb1InternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(Regfmb1InternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(Regfmb1InternalVariables::QBR);

        static constexpr auto WREF = static_cast<size_t>(Regfmb1ExternalVariables::WREF);
        static constexpr auto PREF = static_cast<size_t>(Regfmb1ExternalVariables::PREF);
        static constexpr auto VREF = static_cast<size_t>(Regfmb1ExternalVariables::VREF);
        static constexpr auto QREF = static_cast<size_t>(Regfmb1ExternalVariables::QREF);
        static constexpr auto VR   = static_cast<size_t>(Regfmb1ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Regfmb1ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Regfmb1CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Regfmb1CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = REGFMB1_MANIFEST;

        explicit Regfmb1(const ModelDataT& data);
        ~Regfmb1() override;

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
        RealT speed_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT wref_{ONE<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT qref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  wFlag_{false};
        bool  VdrpFlag_{false};
        bool  QVflag_{true};
        bool  PQflag_{true};
        bool  FFlag_{true};
        bool  ESFlag_{true};
        RealT Re_{ZERO<RealT>};
        RealT Xe_{static_cast<RealT>(0.15)};
        RealT mq_{static_cast<RealT>(0.05)};
        RealT kpv_{ZERO<RealT>};
        RealT kiv_{static_cast<RealT>(5.86)};
        RealT mp_{static_cast<RealT>(0.02)};
        RealT Dwmax_{static_cast<RealT>(0.05)};
        RealT Dwmin_{static_cast<RealT>(-0.05)};
        RealT kpPLL_{static_cast<RealT>(0.1)};
        RealT kiPLL_{static_cast<RealT>(2.0)};
        RealT DwPLLmax_{static_cast<RealT>(0.1)};
        RealT DwPLLmin_{static_cast<RealT>(-0.1)};
        RealT Tp_{static_cast<RealT>(0.02)};
        RealT H_{static_cast<RealT>(2.0)};
        RealT D1_{ZERO<RealT>};
        RealT D2_{static_cast<RealT>(100.0)};
        RealT wD_{static_cast<RealT>(2.0)};
        RealT Issmax_{static_cast<RealT>(1.2)};
        RealT Kf_{ONE<RealT>};
        RealT kI_{static_cast<RealT>(5.0)};
        RealT Ifaultmax_{static_cast<RealT>(2.0)};
        RealT Tpf_{static_cast<RealT>(0.02)};
        RealT TQf_{static_cast<RealT>(0.02)};
        RealT TVf_{static_cast<RealT>(0.02)};
        RealT TIf_{static_cast<RealT>(0.02)};
        RealT Ke_{ONE<RealT>};
        RealT Vpllfrz_{static_cast<RealT>(0.1)};

        /// Derived from the parameters and the initial operating point
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};
        RealT Iss_{ZERO<RealT>};
        RealT Iprio_{ZERO<RealT>};
        RealT Dmax_{ZERO<RealT>};
        RealT RI_{ZERO<RealT>};
        RealT limit_on_{ZERO<RealT>};
        RealT vdrp_on_{ZERO<RealT>};
        RealT pprio_{ZERO<RealT>};
        RealT pll_on_{ZERO<RealT>};
        RealT droop_on_{ZERO<RealT>};
        RealT storage_on_{ZERO<RealT>};
        RealT W0_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

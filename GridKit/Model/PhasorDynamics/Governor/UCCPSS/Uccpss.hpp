/**
 * @file Uccpss.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the UCCPSS governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/UCCPSS/UccpssData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Uccpss`.
      enum class UccpssInternalVariables : size_t
      {
        Z1,    ///< \f$z_1\f$ First turbine state (component base)
        Z2,    ///< \f$z_2\f$ Second turbine state (component base)
        VALVE, ///< \f$V\f$ Fuel valve position (component base)
        XD,    ///< \f$x_D\f$ Speed governor derivative state
        TEX,   ///< \f$T_\mathrm{ex}\f$ Measured exhaust temperature (component base)
        XW,    ///< \f$x_\omega\f$ Acceleration washout state
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        XG,    ///< \f$x_G\f$ Speed governor integral state (component base)
        XA,    ///< \f$x_A\f$ Acceleration control integral state (component base)
        XT,    ///< \f$x_T\f$ Temperature control integral state (component base)
        XH,    ///< \f$x_H\f$ Heat transfer state (component base)
        XMW,   ///< \f$x_\mathrm{MW}\f$ Outer power loop integral state
        XST,   ///< \f$x_\mathrm{ST}\f$ Steam turbine lead-lag state
        VST,   ///< \f$v\f$ Steam valve position
        PD,    ///< \f$P_\mathrm{d}\f$ Drum pressure
        XIP,   ///< \f$x_\mathrm{I}\f$ Pressure controller integral
        EG,    ///< \f$e_G\f$ Limited speed error
        FV,    ///< \f$F_\mathrm{v}\f$ Selected fuel flow demand (component base)
        PT,    ///< \f$P_\mathrm{t}\f$ Throttle pressure
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Uccpss`.
      enum class UccpssExternalVariables : size_t
      {
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
        PELEC,  ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,   ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PMWSET, ///< \f$P^\mathrm{mw}\f$ Outer loop power setpoint on system base
        PAUX,   ///< \f$P^\mathrm{aux}\f$ Auxiliary pressure signal on system base
      };

      enum class UccpssCouplingTerms : size_t
      {
      };

      /**
       * @brief CIGRE 238 single-shaft combined-cycle gas and steam turbine model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Uccpss : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename UccpssData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Uccpss, UccpssData>;

        static constexpr auto Z1    = static_cast<size_t>(UccpssInternalVariables::Z1);
        static constexpr auto Z2    = static_cast<size_t>(UccpssInternalVariables::Z2);
        static constexpr auto VALVE = static_cast<size_t>(UccpssInternalVariables::VALVE);
        static constexpr auto XD    = static_cast<size_t>(UccpssInternalVariables::XD);
        static constexpr auto TEX   = static_cast<size_t>(UccpssInternalVariables::TEX);
        static constexpr auto XW    = static_cast<size_t>(UccpssInternalVariables::XW);
        static constexpr auto XE    = static_cast<size_t>(UccpssInternalVariables::XE);
        static constexpr auto XG    = static_cast<size_t>(UccpssInternalVariables::XG);
        static constexpr auto XA    = static_cast<size_t>(UccpssInternalVariables::XA);
        static constexpr auto XT    = static_cast<size_t>(UccpssInternalVariables::XT);
        static constexpr auto XH    = static_cast<size_t>(UccpssInternalVariables::XH);
        static constexpr auto XMW   = static_cast<size_t>(UccpssInternalVariables::XMW);
        static constexpr auto XST   = static_cast<size_t>(UccpssInternalVariables::XST);
        static constexpr auto VST   = static_cast<size_t>(UccpssInternalVariables::VST);
        static constexpr auto PD    = static_cast<size_t>(UccpssInternalVariables::PD);
        static constexpr auto XIP   = static_cast<size_t>(UccpssInternalVariables::XIP);
        static constexpr auto EG    = static_cast<size_t>(UccpssInternalVariables::EG);
        static constexpr auto FV    = static_cast<size_t>(UccpssInternalVariables::FV);
        static constexpr auto PT    = static_cast<size_t>(UccpssInternalVariables::PT);
        static constexpr auto PMECH = static_cast<size_t>(UccpssInternalVariables::PMECH);

        static constexpr auto OMEGA  = static_cast<size_t>(UccpssExternalVariables::OMEGA);
        static constexpr auto PELEC  = static_cast<size_t>(UccpssExternalVariables::PELEC);
        static constexpr auto PREF   = static_cast<size_t>(UccpssExternalVariables::PREF);
        static constexpr auto PMWSET = static_cast<size_t>(UccpssExternalVariables::PMWSET);
        static constexpr auto PAUX   = static_cast<size_t>(UccpssExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = UCCPSS_MANIFEST;

        explicit Uccpss(const ModelDataT& data);
        ~Uccpss() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

        /// Evaluate the temperature curve of speed.
        __attribute__((always_inline)) inline ScalarT speedCurve(ScalarT omega) const;

        /// Apply the deadband and the limit to the speed error.
        __attribute__((always_inline)) inline ScalarT limitError(ScalarT error) const;

        /// Evaluate the heat curve of the gas turbine power.
        __attribute__((always_inline)) inline ScalarT exhaustHeat(ScalarT power) const;

        RealT pmech_{ZERO<RealT>};
        RealT pgas_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT pmwset_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Rp_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.1)};
        RealT Rv_{static_cast<RealT>(0.06)};
        RealT Kmwp_{ZERO<RealT>};
        RealT Kmwi_{ZERO<RealT>};
        RealT rfmax_{static_cast<RealT>(0.05)};
        RealT rfmin_{static_cast<RealT>(-0.05)};
        RealT Dbd_{ZERO<RealT>};
        RealT Err_{static_cast<RealT>(0.05)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT aset_{static_cast<RealT>(0.01)};
        RealT Kpg_{static_cast<RealT>(10.0)};
        RealT Kig_{static_cast<RealT>(2.0)};
        RealT Kdg_{ZERO<RealT>};
        RealT Tdg_{static_cast<RealT>(0.1)};
        RealT Kpa_{static_cast<RealT>(10.0)};
        RealT Kia_{static_cast<RealT>(10.0)};
        RealT Kpt_{ONE<RealT>};
        RealT Kit_{static_cast<RealT>(0.2)};
        RealT Fmax_{ONE<RealT>};
        RealT FMin_{static_cast<RealT>(0.1)};
        RealT Tlimit_{static_cast<RealT>(0.8667)};
        RealT Tthcp_{static_cast<RealT>(2.5)};
        RealT TnGT_{static_cast<RealT>(10.0)};
        RealT TdGT_{static_cast<RealT>(15.0)};
        RealT TvGT_{static_cast<RealT>(0.5)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{static_cast<RealT>(0.1)};
        RealT Fm_{ONE<RealT>};
        RealT Wfo_{static_cast<RealT>(0.2)};
        RealT Kt_{static_cast<RealT>(1.5)};
        RealT Ttn1_{ZERO<RealT>};
        RealT Ttn2_{ZERO<RealT>};
        RealT Ttd1_{static_cast<RealT>(0.5)};
        RealT Ttd2_{ZERO<RealT>};
        RealT x1_{ZERO<RealT>};
        RealT Fx1_{ZERO<RealT>};
        RealT x2_{ZERO<RealT>};
        RealT Fx2_{ZERO<RealT>};
        RealT x3_{ZERO<RealT>};
        RealT Fx3_{ZERO<RealT>};
        RealT Pgt1_{ZERO<RealT>};
        RealT Qgt1_{ZERO<RealT>};
        RealT Pgt2_{ZERO<RealT>};
        RealT Qgt2_{ZERO<RealT>};
        RealT Pgt3_{ZERO<RealT>};
        RealT Qgt3_{ZERO<RealT>};
        RealT Pgt4_{ZERO<RealT>};
        RealT Qgt4_{ZERO<RealT>};
        RealT Pgt5_{ZERO<RealT>};
        RealT Qgt5_{ZERO<RealT>};
        RealT Pgt6_{ZERO<RealT>};
        RealT Qgt6_{ZERO<RealT>};
        RealT Pgt7_{ZERO<RealT>};
        RealT Qgt7_{ZERO<RealT>};
        RealT Tdrum_{static_cast<RealT>(300.0)};
        RealT Km_{static_cast<RealT>(0.15)};
        RealT TvST_{static_cast<RealT>(0.5)};
        RealT Kp_{static_cast<RealT>(10.0)};
        RealT Ki_{static_cast<RealT>(2.0)};
        RealT TnST_{static_cast<RealT>(3.0)};
        RealT TdST_{static_cast<RealT>(10.0)};
        RealT Qs_{ZERO<RealT>};
        RealT Bv_{ZERO<RealT>};
        RealT Pref_{static_cast<RealT>(0.5)};
        RealT TrateST_{static_cast<RealT>(50.0)};

        /// Derived from the parameters and the initial operating point
        RealT dband_{ZERO<RealT>};
        RealT errmax_{ZERO<RealT>};
        RealT tden2_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};
        RealT heat_on_{ZERO<RealT>};
        RealT steam_scale_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

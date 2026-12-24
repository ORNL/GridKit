/**
 * @file Ggov3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GGOV3 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV3/Ggov3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Ggov3`.
      enum class Ggov3InternalVariables : size_t
      {
        PMEAS,  ///< \f$P_\mathrm{elec}^\mathrm{meas}\f$ Measured electrical power (component base)
        XD,     ///< \f$x_D\f$ Governor differential control state
        XI,     ///< \f$x_I\f$ Governor integral control state (component base)
        XACT,   ///< \f$x_\mathrm{act}\f$ Turbine actuator or valve stroke (component base)
        XTURB,  ///< \f$x_\mathrm{turb}\f$ Turbine lead-lag state (component base)
        XLOAD,  ///< \f$x_\mathrm{load}\f$ Turbine load-limiter lag state (component base)
        XLDINT, ///< \f$x_\mathrm{ldint}\f$ Turbine load integral-control state (component base)
        XMW,    ///< \f$x_\mathrm{mw}\f$ Supervisory load-control state
        XACC,   ///< \f$x_\mathrm{acc}\f$ Acceleration-control state
        XTEMP,  ///< \f$x_\mathrm{temp}\f$ Temperature-detection lead-lag state (component base)
        XTRACK, ///< \f$x_\mathrm{sr}\f$ Tracked fuel demand of the acceleration control (component base)
        EG,     ///< \f$e_G\f$ Limited governor error
        FSRN,   ///< \f$f_\mathrm{srn}\f$ Normal governor request (component base)
        FSRA,   ///< \f$f_\mathrm{sra}\f$ Acceleration-control request (component base)
        FSRT,   ///< \f$f_\mathrm{srt}\f$ Temperature/load request (component base)
        FSR,    ///< \f$f_\mathrm{sr}\f$ Selected governor request (component base)
        PMECH,  ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Ggov3`.
      enum class Ggov3ExternalVariables : size_t
      {
        PREF,   ///< \f$P_\mathrm{ref}\f$ Governor reference on system base
        PAUX,   ///< \f$P_\mathrm{aux}\f$ Auxiliary power input on system base
        PMWSET, ///< \f$P_\mathrm{mwset}\f$ Supervisory MW setpoint on system base
        PELEC,  ///< \f$P_\mathrm{elec}\f$ Electrical active power on system base
        LDREF,  ///< \f$L_\mathrm{dref}^\mathrm{ext}\f$ External load reference on system base
        OMEGA,  ///< \f$\omega\f$ Machine speed deviation
      };

      enum class Ggov3CouplingTerms : size_t
      {
      };

      /**
       * @brief General governor-turbine model with a nonlinear speed filter.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ggov3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ggov3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ggov3, Ggov3Data>;

        static constexpr auto PMEAS  = static_cast<size_t>(Ggov3InternalVariables::PMEAS);
        static constexpr auto XD     = static_cast<size_t>(Ggov3InternalVariables::XD);
        static constexpr auto XI     = static_cast<size_t>(Ggov3InternalVariables::XI);
        static constexpr auto XACT   = static_cast<size_t>(Ggov3InternalVariables::XACT);
        static constexpr auto XTURB  = static_cast<size_t>(Ggov3InternalVariables::XTURB);
        static constexpr auto XLOAD  = static_cast<size_t>(Ggov3InternalVariables::XLOAD);
        static constexpr auto XLDINT = static_cast<size_t>(Ggov3InternalVariables::XLDINT);
        static constexpr auto XMW    = static_cast<size_t>(Ggov3InternalVariables::XMW);
        static constexpr auto XACC   = static_cast<size_t>(Ggov3InternalVariables::XACC);
        static constexpr auto XTEMP  = static_cast<size_t>(Ggov3InternalVariables::XTEMP);
        static constexpr auto XTRACK = static_cast<size_t>(Ggov3InternalVariables::XTRACK);
        static constexpr auto EG     = static_cast<size_t>(Ggov3InternalVariables::EG);
        static constexpr auto FSRN   = static_cast<size_t>(Ggov3InternalVariables::FSRN);
        static constexpr auto FSRA   = static_cast<size_t>(Ggov3InternalVariables::FSRA);
        static constexpr auto FSRT   = static_cast<size_t>(Ggov3InternalVariables::FSRT);
        static constexpr auto FSR    = static_cast<size_t>(Ggov3InternalVariables::FSR);
        static constexpr auto PMECH  = static_cast<size_t>(Ggov3InternalVariables::PMECH);

        static constexpr auto PREF   = static_cast<size_t>(Ggov3ExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(Ggov3ExternalVariables::PAUX);
        static constexpr auto PMWSET = static_cast<size_t>(Ggov3ExternalVariables::PMWSET);
        static constexpr auto PELEC  = static_cast<size_t>(Ggov3ExternalVariables::PELEC);
        static constexpr auto LDREF  = static_cast<size_t>(Ggov3ExternalVariables::LDREF);
        static constexpr auto OMEGA  = static_cast<size_t>(Ggov3ExternalVariables::OMEGA);

      public:
        static constexpr const auto& manifest = GGOV3_MANIFEST;

        explicit Ggov3(const ModelDataT& data);
        ~Ggov3() override;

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

        /// Apply the deadband and the limits to the governor error.
        __attribute__((always_inline)) inline ScalarT limitError(ScalarT error) const;

        /// Apply the nonlinear speed filter and its limits.
        __attribute__((always_inline)) inline ScalarT filterSpeed(ScalarT omega) const;

        RealT pmech_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT pmwset_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT ldref_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        IdxT  Rselect_{1};
        IdxT  Flag_{1};
        RealT R_{static_cast<RealT>(0.04)};
        RealT Tpelec_{ONE<RealT>};
        RealT Maxerr_{static_cast<RealT>(0.05)};
        RealT Minerr_{static_cast<RealT>(-0.05)};
        RealT Kpgov_{static_cast<RealT>(10.0)};
        RealT Kigov_{static_cast<RealT>(2.0)};
        RealT Kdgov_{ZERO<RealT>};
        RealT Tdgov_{ONE<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{static_cast<RealT>(0.15)};
        RealT Tact_{static_cast<RealT>(0.5)};
        RealT Kturb_{static_cast<RealT>(1.5)};
        RealT Wfnl_{static_cast<RealT>(0.2)};
        RealT Tb_{static_cast<RealT>(0.1)};
        RealT Tc_{ZERO<RealT>};
        RealT Teng_{ZERO<RealT>};
        RealT Tfload_{static_cast<RealT>(3.0)};
        RealT Kpload_{static_cast<RealT>(2.0)};
        RealT Kiload_{static_cast<RealT>(0.67)};
        RealT Ldref_{ONE<RealT>};
        RealT Dm_{ZERO<RealT>};
        RealT Ropen_{static_cast<RealT>(0.1)};
        RealT Rclose_{static_cast<RealT>(-0.1)};
        RealT Kimw_{ZERO<RealT>};
        RealT Aset_{static_cast<RealT>(0.01)};
        RealT Ka_{static_cast<RealT>(10.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Db_{ZERO<RealT>};
        RealT Tsa_{static_cast<RealT>(4.0)};
        RealT Tsb_{static_cast<RealT>(5.0)};
        RealT Rup_{static_cast<RealT>(99.0)};
        RealT Rdown_{static_cast<RealT>(-99.0)};
        RealT Tbd_{ZERO<RealT>};
        RealT Tcd_{ZERO<RealT>};
        RealT ffa_{ZERO<RealT>};
        RealT ffb_{ZERO<RealT>};
        RealT ffc_{ONE<RealT>};
        RealT dnrate_{ZERO<RealT>};
        RealT dnhi_{static_cast<RealT>(0.05)};
        RealT dnlo_{static_cast<RealT>(-0.05)};
        RealT t1_{ZERO<RealT>};
        RealT t2_{ZERO<RealT>};
        RealT t3_{ZERO<RealT>};
        RealT t4_{ZERO<RealT>};
        RealT t5_{ZERO<RealT>};
        RealT n1_{ZERO<RealT>};
        RealT n2_{ZERO<RealT>};
        RealT n3_{ZERO<RealT>};
        RealT n4_{ZERO<RealT>};
        RealT n5_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT pe_on_{ZERO<RealT>};
        RealT valve_on_{ZERO<RealT>};
        RealT out_on_{ZERO<RealT>};
        RealT speed_on_{ZERO<RealT>};
        RealT acc_on_{ZERO<RealT>};
        RealT rate_gov_{ZERO<RealT>};
        RealT int_gov_{ZERO<RealT>};
        RealT rate_load_{ZERO<RealT>};
        RealT int_load_{ZERO<RealT>};
        RealT damping_{ZERO<RealT>};
        RealT exponent_{ZERO<RealT>};
        RealT ldref_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

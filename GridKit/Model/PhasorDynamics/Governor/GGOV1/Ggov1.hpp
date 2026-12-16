/**
 * @file Ggov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the GGOV1 turbine-governor model.
 */

#pragma once

#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GGOV1/Ggov1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables and residual rows. The first ten follow Figure 1.
      enum class Ggov1InternalVariables : size_t
      {
        PELEC_MEAS, ///< \f$P_\mathrm{elec}^\mathrm{meas}\f$ Measured electrical power (state 1)
        XD,         ///< \f$x_D\f$ Governor derivative filter (state 2)
        XI,         ///< \f$x_I\f$ Governor integral control (state 3)
        XACT,       ///< \f$x_\mathrm{act}\f$ Valve stroke (state 4)
        XTURB,      ///< \f$x_\mathrm{turb}\f$ Turbine lead-lag (state 5)
        XLOAD,      ///< \f$x_\mathrm{load}\f$ Load-limiter lag (state 6)
        XLDINT,     ///< \f$x_\mathrm{ldint}\f$ Load-limiter integral control (state 7)
        XMW,        ///< \f$x_\mathrm{mw}\f$ Supervisory MW control (state 8)
        XACC,       ///< \f$x_\mathrm{acc}\f$ Filtered speed deviation (state 9)
        XTEMP,      ///< \f$x_\mathrm{temp}\f$ Temperature detection (state 10)
        XTRACK,     ///< \f$x_\mathrm{track}\f$ Selected fuel command tracking state
        FSRN,       ///< \f$f_\mathrm{srn}\f$ Normal governor request
        FSR,        ///< \f$f_\mathrm{sr}\f$ Selected governor request closing the feedback paths
        PMECH,      ///< \f$P_\mathrm{m}\f$ Mechanical power output on system base
        M_INJ,      ///< \f$m^\mathrm{inj}\f$ Requested gas injection on system base
      };

      /// External variables supplied through the GGOV1 input signals.
      enum class Ggov1ExternalVariables : size_t
      {
        PREF   = static_cast<size_t>(Ggov1SignalInputs::pref),   ///< \f$P_\mathrm{ref}\f$ Governor reference
        PAUX   = static_cast<size_t>(Ggov1SignalInputs::paux),   ///< \f$P_\mathrm{aux}\f$ Auxiliary power reference
        PMWSET = static_cast<size_t>(Ggov1SignalInputs::pmwset), ///< \f$P_\mathrm{mwset}\f$ Supervisory power setpoint
        PELEC  = static_cast<size_t>(Ggov1SignalInputs::pelec),  ///< \f$P_\mathrm{elec}\f$ Electrical active power
        LDREF  = static_cast<size_t>(Ggov1SignalInputs::ldref),  ///< \f$L_\mathrm{dref}\f$ Load-limiter reference
        OMEGA  = static_cast<size_t>(Ggov1SignalInputs::speed),  ///< \f$\omega\f$ Machine speed deviation
        M_GAS  = static_cast<size_t>(Ggov1SignalInputs::m_gas),  ///< \f$m_\mathrm{gas}\f$ Delivered gas injection
      };

      /**
       * @brief General turbine-governor with speed, load, and acceleration controls.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ggov1 : public Component<scalar_type, index_type>
      {
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = Ggov1Data<RealT, IdxT>;
        using SignalPortsT = SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ggov1, Ggov1Data>;

      public:
        /// Construct the governor from its parameters and monitor selections.
        explicit Ggov1(const ModelDataT& data);
        ~Ggov1() override;

        /// Assign the component ID used by the system model.
        int                        setGridKitComponentID(IdxT component_id) override final;
        /// Allocate model vectors and link the outputs.
        int                        allocate() override final;
        /// Check parameter ranges, power bases, and port connections.
        Model::ConfigurationChecks verify() const override final;
        /// Initialize the controls from the machine's mechanical-power seed.
        int                        initialize() override final;
        /// Check delivered fuel after the connected Injection has initialized.
        bool                       initialFuelMatches() const;
        /// Tag differential variables for the configured control blocks.
        int                        tagDifferentiable() override final;
        /// Set absolute tolerances for the model variables.
        int                        setAbsoluteTolerance(RealT rel_tol) override final;
        /// Map connected input signals to their global variable indices.
        int                        setSignalIndices() override final;
        /// Read the input signals and evaluate the governor residual.
        int                        evaluateResidual() override final;
        /// Evaluate the Jacobian using the selected differentiation backend.
        int                        evaluateJacobian() override final;

        /// Signal ports used to connect the governor to the machine and controls.
        SignalPortsT& getPorts()
        {
          return ports_;
        }

        /// Monitor for the configured governor quantities.
        const Model::VariableMonitorBase* getMonitor() const override;

        /**
         * @brief Evaluate the internal residual for the solver and Enzyme.
         * @param[in] y Internal variables.
         * @param[in] yp Time derivatives of the internal variables.
         * @param[in] wb Unused bus variables.
         * @param[in] ws Input signals on system base.
         * @param[out] f Internal residual rows.
         */
        [[gnu::always_inline]] inline int evaluateInternalResidual(
            const ScalarT* y, const ScalarT* yp, const ScalarT* wb, const ScalarT* ws, ScalarT* f);

      private:
        static constexpr auto PELEC_MEAS = static_cast<size_t>(Ggov1InternalVariables::PELEC_MEAS);
        static constexpr auto XD         = static_cast<size_t>(Ggov1InternalVariables::XD);
        static constexpr auto XI         = static_cast<size_t>(Ggov1InternalVariables::XI);
        static constexpr auto XACT       = static_cast<size_t>(Ggov1InternalVariables::XACT);
        static constexpr auto XTURB      = static_cast<size_t>(Ggov1InternalVariables::XTURB);
        static constexpr auto XLOAD      = static_cast<size_t>(Ggov1InternalVariables::XLOAD);
        static constexpr auto XLDINT     = static_cast<size_t>(Ggov1InternalVariables::XLDINT);
        static constexpr auto XMW        = static_cast<size_t>(Ggov1InternalVariables::XMW);
        static constexpr auto XACC       = static_cast<size_t>(Ggov1InternalVariables::XACC);
        static constexpr auto XTEMP      = static_cast<size_t>(Ggov1InternalVariables::XTEMP);
        static constexpr auto XTRACK     = static_cast<size_t>(Ggov1InternalVariables::XTRACK);
        static constexpr auto FSRN       = static_cast<size_t>(Ggov1InternalVariables::FSRN);
        static constexpr auto FSR        = static_cast<size_t>(Ggov1InternalVariables::FSR);
        static constexpr auto PMECH      = static_cast<size_t>(Ggov1InternalVariables::PMECH);
        static constexpr auto M_INJ      = static_cast<size_t>(Ggov1InternalVariables::M_INJ);

        static constexpr auto PREF   = static_cast<size_t>(Ggov1ExternalVariables::PREF);
        static constexpr auto PAUX   = static_cast<size_t>(Ggov1ExternalVariables::PAUX);
        static constexpr auto PMWSET = static_cast<size_t>(Ggov1ExternalVariables::PMWSET);
        static constexpr auto PELEC  = static_cast<size_t>(Ggov1ExternalVariables::PELEC);
        static constexpr auto LDREF  = static_cast<size_t>(Ggov1ExternalVariables::LDREF);
        static constexpr auto OMEGA  = static_cast<size_t>(Ggov1ExternalVariables::OMEGA);
        static constexpr auto M_GAS  = static_cast<size_t>(Ggov1ExternalVariables::M_GAS);

        /// Read the configured governor parameters.
        void initializeParameters(const ModelDataT& data);
        /// Bind monitor selections to governor quantities.
        void initializeMonitor();

        struct FuelRequests
        {
          ScalarT acceleration;
          ScalarT load;
          ScalarT normal;
          ScalarT governor_error;
          ScalarT load_error;
        };

        /// Fuel requests shared by the residual, initialization and monitors.
        [[gnu::always_inline]] inline FuelRequests fuelRequests(const ScalarT* y, const ScalarT* ws) const;
        /// Apply the enabled low-value selectors and valve limits.
        [[gnu::always_inline]] inline ScalarT      selectFuel(ScalarT normal, ScalarT load, ScalarT acceleration) const;
        /// Read connected signals and fill unconnected inputs with their operating values.
        void                                       readSignals(ScalarT* ws) const;

        // Parameter-only coefficients for the residual and sparse differentiation.
        RealT electrical_feedback_{}, valve_feedback_{}, governor_feedback_{};
        RealT governor_tracking_{}, governor_integral_{}, load_tracking_{}, load_integral_{};
        RealT derivative_gain_{}, acceleration_gain_{};
        RealT load_enabled_{}, acceleration_enabled_{}, tracking_time_{};
        RealT stroke_fuel_{1.0}, delivered_fuel_{0.0};

        RealT pref_{0.0};
        RealT pmwset_{0.0};
        RealT Trate_{0.0};
        int   Rselect_{1};
        bool  Flag_{true};
        RealT R_{0.05};
        RealT Tpelec_{0.0};
        RealT Maxerr_{1.0};
        RealT Minerr_{-1.0};
        RealT Kpgov_{10.0};
        RealT Kigov_{1.0};
        RealT Kdgov_{0.0};
        RealT Tdgov_{0.0};
        RealT Vmax_{1.0};
        RealT Vmin_{0.0};
        RealT Tact_{0.1};
        RealT Ropen_{1.0};
        RealT Rclose_{-1.0};
        RealT Kturb_{1.0};
        RealT Wfnl_{0.0};
        RealT Tb_{0.0};
        RealT Tc_{0.0};
        RealT Tfload_{0.0};
        RealT Kpload_{0.0};
        RealT Kiload_{0.0};
        RealT Ldref_{1.0};
        RealT Dm_{0.0};
        RealT Kimw_{0.0};
        RealT Aset_{0.0};
        RealT Ka_{0.0};
        RealT Ta_{0.0};
        RealT Ttrack_{0.01};
        RealT Tsa_{0.0};
        RealT Tsb_{0.0};
        RealT Km_{0.0};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

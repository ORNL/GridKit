/**
 * @file H6e.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the H6E governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6E/H6eData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `H6e`.
      enum class H6eInternalVariables : size_t
      {
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        XW,    ///< \f$x_\omega\f$ Filtered speed deviation
        XI,    ///< \f$x_I\f$ Integral controller state (component base)
        XD,    ///< \f$x_D\f$ Derivative washout state
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        BH,    ///< \f$b_H\f$ Blade demand after the cam deadband
        BB,    ///< \f$b_B\f$ Blade position
        Q,     ///< \f$q\f$ Turbine flow (component base)
        XR,    ///< \f$x_R\f$ Ramped reference (component base)
        GC,    ///< \f$g_C\f$ Gate command (component base)
        BC,    ///< \f$b_C\f$ Blade cam output
        AF,    ///< \f$a_F\f$ Turbine flow area (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PT,    ///< \f$P_T\f$ Turbine power at rated head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `H6e`.
      enum class H6eExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary active-power signal on system base
      };

      enum class H6eCouplingTerms : size_t
      {
      };

      /**
       * @brief Hydro turbine-governor model with a PID controller, speed or load control, a gate buffer, and Kaplan blade control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class H6e : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename H6eData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<H6e, H6eData>;

        static constexpr auto XE    = static_cast<size_t>(H6eInternalVariables::XE);
        static constexpr auto XW    = static_cast<size_t>(H6eInternalVariables::XW);
        static constexpr auto XI    = static_cast<size_t>(H6eInternalVariables::XI);
        static constexpr auto XD    = static_cast<size_t>(H6eInternalVariables::XD);
        static constexpr auto V     = static_cast<size_t>(H6eInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(H6eInternalVariables::G);
        static constexpr auto BH    = static_cast<size_t>(H6eInternalVariables::BH);
        static constexpr auto BB    = static_cast<size_t>(H6eInternalVariables::BB);
        static constexpr auto Q     = static_cast<size_t>(H6eInternalVariables::Q);
        static constexpr auto XR    = static_cast<size_t>(H6eInternalVariables::XR);
        static constexpr auto GC    = static_cast<size_t>(H6eInternalVariables::GC);
        static constexpr auto BC    = static_cast<size_t>(H6eInternalVariables::BC);
        static constexpr auto AF    = static_cast<size_t>(H6eInternalVariables::AF);
        static constexpr auto HEAD  = static_cast<size_t>(H6eInternalVariables::HEAD);
        static constexpr auto PT    = static_cast<size_t>(H6eInternalVariables::PT);
        static constexpr auto PMECH = static_cast<size_t>(H6eInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(H6eExternalVariables::OMEGA);
        static constexpr auto FREQ  = static_cast<size_t>(H6eExternalVariables::FREQ);
        static constexpr auto PELEC = static_cast<size_t>(H6eExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(H6eExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(H6eExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = H6E_MANIFEST;

        explicit H6e(const ModelDataT& data);
        ~H6e() override;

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

        /// Apply the blade servo deadband in percent of stroke.
        static __attribute__((always_inline)) inline ScalarT strokeDeadband(ScalarT error, RealT width);

        /// Evaluate the blade cam curve.
        __attribute__((always_inline)) inline ScalarT bladeStroke(ScalarT gate) const;

        /// Evaluate the turbine power curve.
        __attribute__((always_inline)) inline ScalarT turbinePower(ScalarT flow) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        IdxT  fd_{0};
        RealT re_{static_cast<RealT>(0.05)};
        RealT rg_{static_cast<RealT>(0.05)};
        RealT tpe_{static_cast<RealT>(0.05)};
        RealT tsp_{static_cast<RealT>(0.05)};
        RealT kp_{static_cast<RealT>(1.8)};
        RealT ki_{static_cast<RealT>(0.25)};
        RealT kd_{static_cast<RealT>(0.3)};
        RealT td_{static_cast<RealT>(0.05)};
        RealT velm_{static_cast<RealT>(0.2)};
        RealT gmax_{ONE<RealT>};
        RealT gmin_{ZERO<RealT>};
        RealT buf_{ZERO<RealT>};
        RealT buv_{ZERO<RealT>};
        RealT kg_{static_cast<RealT>(2.0)};
        RealT tg_{static_cast<RealT>(0.05)};
        RealT blg_{ZERO<RealT>};
        RealT dbbd_{ZERO<RealT>};
        RealT tbd_{static_cast<RealT>(0.5)};
        RealT blb_{ZERO<RealT>};
        RealT dbbs_{ZERO<RealT>};
        RealT tbs_{static_cast<RealT>(2.0)};
        RealT bgvmin_{ZERO<RealT>};
        RealT blv_{static_cast<RealT>(0.1)};
        RealT dturb_{static_cast<RealT>(0.5)};
        RealT pgc_{static_cast<RealT>(0.1)};
        RealT deff_{static_cast<RealT>(0.5)};
        RealT hdam_{ONE<RealT>};
        RealT tw_{ONE<RealT>};
        RealT sprate_{ZERO<RealT>};
        RealT gv0_{static_cast<RealT>(0.11)};
        RealT gv1_{static_cast<RealT>(0.29)};
        RealT gv2_{static_cast<RealT>(0.62)};
        RealT gv3_{static_cast<RealT>(0.7)};
        RealT gv4_{static_cast<RealT>(0.74)};
        RealT gv5_{static_cast<RealT>(0.8)};
        RealT gv6_{static_cast<RealT>(0.85)};
        RealT gv7_{static_cast<RealT>(0.9)};
        RealT gv8_{static_cast<RealT>(0.95)};
        RealT gv9_{ONE<RealT>};
        RealT pgv0_{ZERO<RealT>};
        RealT pgv1_{static_cast<RealT>(0.19)};
        RealT pgv2_{static_cast<RealT>(0.68)};
        RealT pgv3_{static_cast<RealT>(0.8)};
        RealT pgv4_{static_cast<RealT>(0.84)};
        RealT pgv5_{static_cast<RealT>(0.91)};
        RealT pgv6_{static_cast<RealT>(0.95)};
        RealT pgv7_{static_cast<RealT>(0.975)};
        RealT pgv8_{ONE<RealT>};
        RealT pgv9_{ONE<RealT>};
        RealT bgv0_{ONE<RealT>};
        RealT bgv1_{ONE<RealT>};
        RealT bgv2_{ONE<RealT>};
        RealT bgv3_{ONE<RealT>};
        RealT bgv4_{ONE<RealT>};
        RealT bgv5_{ONE<RealT>};
        RealT bgv6_{ONE<RealT>};
        RealT bgv7_{ONE<RealT>};
        RealT bgv8_{ONE<RealT>};
        RealT bgv9_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT freq_on_{ZERO<RealT>};
        RealT load_on_{ZERO<RealT>};
        RealT ramp_on_{ZERO<RealT>};
        RealT buffer_on_{ZERO<RealT>};
        RealT area_min_{ZERO<RealT>};
        RealT flow_closed_{ZERO<RealT>};
        RealT flow0_{ZERO<RealT>};
        RealT flow1_{ZERO<RealT>};
        RealT flow2_{ZERO<RealT>};
        RealT flow3_{ZERO<RealT>};
        RealT flow4_{ZERO<RealT>};
        RealT flow5_{ZERO<RealT>};
        RealT flow6_{ZERO<RealT>};
        RealT flow7_{ZERO<RealT>};
        RealT flow8_{ZERO<RealT>};
        RealT flow9_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

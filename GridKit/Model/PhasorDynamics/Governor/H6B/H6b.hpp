/**
 * @file H6b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the H6B governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6B/H6bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `H6b`.
      enum class H6bInternalVariables : size_t
      {
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        XW,    ///< \f$x_\omega\f$ Filtered speed deviation
        XI,    ///< \f$x_I\f$ Integral controller state (component base)
        XD,    ///< \f$x_D\f$ Derivative washout state
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        XC,    ///< \f$x_C\f$ Blade cam input
        AB,    ///< \f$a_B\f$ Blade flow factor
        Q,     ///< \f$q\f$ Turbine flow (component base)
        XF,    ///< \f$x_F\f$ Pre-positioning signal (component base)
        UPI,   ///< \f$u_\mathrm{PI}\f$ Limited proportional-integral output (component base)
        GC,    ///< \f$g_C\f$ Gate command (component base)
        BC,    ///< \f$b_C\f$ Blade factor demand
        AF,    ///< \f$a_F\f$ Turbine flow area (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `H6b`.
      enum class H6bExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        FREQ,  ///< \f$f\f$ Bus frequency
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
      };

      enum class H6bCouplingTerms : size_t
      {
      };

      /**
       * @brief Hydro turbine-governor model with a PID controller, power pre-positioning, and Kaplan blade control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class H6b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename H6bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<H6b, H6bData>;

        static constexpr auto XE    = static_cast<size_t>(H6bInternalVariables::XE);
        static constexpr auto XW    = static_cast<size_t>(H6bInternalVariables::XW);
        static constexpr auto XI    = static_cast<size_t>(H6bInternalVariables::XI);
        static constexpr auto XD    = static_cast<size_t>(H6bInternalVariables::XD);
        static constexpr auto V     = static_cast<size_t>(H6bInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(H6bInternalVariables::G);
        static constexpr auto XC    = static_cast<size_t>(H6bInternalVariables::XC);
        static constexpr auto AB    = static_cast<size_t>(H6bInternalVariables::AB);
        static constexpr auto Q     = static_cast<size_t>(H6bInternalVariables::Q);
        static constexpr auto XF    = static_cast<size_t>(H6bInternalVariables::XF);
        static constexpr auto UPI   = static_cast<size_t>(H6bInternalVariables::UPI);
        static constexpr auto GC    = static_cast<size_t>(H6bInternalVariables::GC);
        static constexpr auto BC    = static_cast<size_t>(H6bInternalVariables::BC);
        static constexpr auto AF    = static_cast<size_t>(H6bInternalVariables::AF);
        static constexpr auto HEAD  = static_cast<size_t>(H6bInternalVariables::HEAD);
        static constexpr auto PMECH = static_cast<size_t>(H6bInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(H6bExternalVariables::OMEGA);
        static constexpr auto FREQ  = static_cast<size_t>(H6bExternalVariables::FREQ);
        static constexpr auto PELEC = static_cast<size_t>(H6bExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(H6bExternalVariables::PREF);

      public:
        static constexpr const auto& manifest = H6B_MANIFEST;

        explicit H6b(const ModelDataT& data);
        ~H6b() override;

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

        /// Evaluate the gate flow area curve.
        __attribute__((always_inline)) inline ScalarT gateArea(ScalarT gate) const;

        /// Evaluate the blade cam curve.
        __attribute__((always_inline)) inline ScalarT bladeFactor(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        IdxT  Fd_{0};
        RealT Tsp_{static_cast<RealT>(0.05)};
        RealT Tpe_{static_cast<RealT>(0.05)};
        RealT Re_{ZERO<RealT>};
        RealT Rg_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(1.8)};
        RealT Ki_{static_cast<RealT>(0.25)};
        RealT Kd_{static_cast<RealT>(0.3)};
        RealT Td_{static_cast<RealT>(0.05)};
        RealT Ttp_{ZERO<RealT>};
        RealT Kfp_{ZERO<RealT>};
        RealT Tff_{ONE<RealT>};
        RealT Vtp_{static_cast<RealT>(0.1)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Kg_{static_cast<RealT>(2.0)};
        RealT Tg_{static_cast<RealT>(0.05)};
        RealT Velm_{static_cast<RealT>(0.2)};
        RealT Gatebl_{ZERO<RealT>};
        RealT Dturb_{static_cast<RealT>(0.5)};
        RealT Dbbld_{ZERO<RealT>};
        RealT Tbf_{static_cast<RealT>(0.5)};
        RealT Blbld_{ZERO<RealT>};
        RealT Tbs_{static_cast<RealT>(2.0)};
        RealT Tw_{ONE<RealT>};
        RealT Hdam_{ONE<RealT>};
        RealT Deff_{static_cast<RealT>(0.5)};
        RealT Pnl_{static_cast<RealT>(0.08)};
        RealT Gv0_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Gv6_{ZERO<RealT>};
        RealT Gv7_{ZERO<RealT>};
        RealT Gv8_{ZERO<RealT>};
        RealT Gv9_{ZERO<RealT>};
        RealT Agv0_{ZERO<RealT>};
        RealT Agv1_{ZERO<RealT>};
        RealT Agv2_{ZERO<RealT>};
        RealT Agv3_{ZERO<RealT>};
        RealT Agv4_{ZERO<RealT>};
        RealT Agv5_{ZERO<RealT>};
        RealT Agv6_{ZERO<RealT>};
        RealT Agv7_{ZERO<RealT>};
        RealT Agv8_{ZERO<RealT>};
        RealT Agv9_{ZERO<RealT>};
        RealT Bgv0_{ZERO<RealT>};
        RealT Bgv1_{ZERO<RealT>};
        RealT Bgv2_{ZERO<RealT>};
        RealT Bgv3_{ZERO<RealT>};
        RealT Bgv4_{ZERO<RealT>};
        RealT Bgv5_{ZERO<RealT>};
        RealT Bgv6_{ZERO<RealT>};
        RealT Bgv7_{ZERO<RealT>};
        RealT Bgv8_{ZERO<RealT>};
        RealT Bgv9_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT freq_on_{ZERO<RealT>};
        RealT error_on_{ZERO<RealT>};
        RealT curves_{ZERO<RealT>};
        RealT pinit_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

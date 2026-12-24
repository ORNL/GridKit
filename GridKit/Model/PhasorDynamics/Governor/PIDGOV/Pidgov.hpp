/**
 * @file Pidgov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the PIDGOV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/PIDGOV/PidgovData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Pidgov`.
      enum class PidgovInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Penstock state (component base)
        XREG,  ///< \f$x_\mathrm{reg}\f$ Filtered droop signal
        XI,    ///< \f$x_I\f$ Integral controller state
        X1,    ///< \f$x_1\f$ Filtered proportional-integral output
        XD,    ///< \f$x_D\f$ Derivative washout state
        X2,    ///< \f$x_2\f$ Gate demand (component base)
        G,     ///< \f$g\f$ Gate position (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Pidgov`.
      enum class PidgovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class PidgovCouplingTerms : size_t
      {
      };

      /**
       * @brief PID hydro turbine-governor model with electrical power or gate position droop.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Pidgov : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename PidgovData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Pidgov, PidgovData>;

        static constexpr auto XT    = static_cast<size_t>(PidgovInternalVariables::XT);
        static constexpr auto XREG  = static_cast<size_t>(PidgovInternalVariables::XREG);
        static constexpr auto XI    = static_cast<size_t>(PidgovInternalVariables::XI);
        static constexpr auto X1    = static_cast<size_t>(PidgovInternalVariables::X1);
        static constexpr auto XD    = static_cast<size_t>(PidgovInternalVariables::XD);
        static constexpr auto X2    = static_cast<size_t>(PidgovInternalVariables::X2);
        static constexpr auto G     = static_cast<size_t>(PidgovInternalVariables::G);
        static constexpr auto PGV   = static_cast<size_t>(PidgovInternalVariables::PGV);
        static constexpr auto PMECH = static_cast<size_t>(PidgovInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(PidgovExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(PidgovExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(PidgovExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(PidgovExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = PIDGOV_MANIFEST;

        explicit Pidgov(const ModelDataT& data);
        ~Pidgov() override;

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

        /// Evaluate the gate-to-power curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        IdxT  Feedback_{1};
        RealT Rperm_{static_cast<RealT>(0.05)};
        RealT Treg_{static_cast<RealT>(0.05)};
        RealT Kp_{static_cast<RealT>(2.0)};
        RealT Ki_{static_cast<RealT>(0.4)};
        RealT Kd_{static_cast<RealT>(0.5)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Tb_{static_cast<RealT>(0.4)};
        RealT Dturb_{ZERO<RealT>};
        RealT G0_{static_cast<RealT>(0.1)};
        RealT G1_{static_cast<RealT>(0.4)};
        RealT P1_{static_cast<RealT>(0.4)};
        RealT G2_{static_cast<RealT>(0.8)};
        RealT P2_{static_cast<RealT>(0.9)};
        RealT P3_{ONE<RealT>};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Atw_{ONE<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT Velmax_{static_cast<RealT>(0.1)};
        RealT Velmin_{static_cast<RealT>(-0.1)};

        /// Derived from the parameters and the initial operating point
        RealT gate_on_{ZERO<RealT>};
        RealT Tz_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

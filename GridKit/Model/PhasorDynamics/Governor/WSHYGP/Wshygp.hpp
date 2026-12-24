/**
 * @file Wshygp.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WSHYGP governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WSHYGP/WshygpData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wshygp`.
      enum class WshygpInternalVariables : size_t
      {
        XT,    ///< \f$x_T\f$ Turbine lead-lag state (component base)
        X1,    ///< \f$x_1\f$ Filtered control error
        XI,    ///< \f$x_I\f$ Integral controller state (component base)
        X2,    ///< \f$x_2\f$ Derivative washout state
        XE,    ///< \f$x_\mathrm{e}\f$ Filtered electrical power (component base)
        V,     ///< \f$v\f$ Gate velocity
        G,     ///< \f$g\f$ Gate position (component base)
        C,     ///< \f$c\f$ Governor output (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gain-curve power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Wshygp`.
      enum class WshygpExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class WshygpCouplingTerms : size_t
      {
      };

      /**
       * @brief WECC GP hydro turbine-governor model with a PID controller and a linear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wshygp : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WshygpData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wshygp, WshygpData>;

        static constexpr auto XT    = static_cast<size_t>(WshygpInternalVariables::XT);
        static constexpr auto X1    = static_cast<size_t>(WshygpInternalVariables::X1);
        static constexpr auto XI    = static_cast<size_t>(WshygpInternalVariables::XI);
        static constexpr auto X2    = static_cast<size_t>(WshygpInternalVariables::X2);
        static constexpr auto XE    = static_cast<size_t>(WshygpInternalVariables::XE);
        static constexpr auto V     = static_cast<size_t>(WshygpInternalVariables::V);
        static constexpr auto G     = static_cast<size_t>(WshygpInternalVariables::G);
        static constexpr auto C     = static_cast<size_t>(WshygpInternalVariables::C);
        static constexpr auto PGV   = static_cast<size_t>(WshygpInternalVariables::PGV);
        static constexpr auto PMECH = static_cast<size_t>(WshygpInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(WshygpExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(WshygpExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(WshygpExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(WshygpExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = WSHYGP_MANIFEST;

        explicit Wshygp(const ModelDataT& data);
        ~Wshygp() override;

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

        /// Evaluate the nonlinear gain curve.
        __attribute__((always_inline)) inline ScalarT gatePower(ScalarT gate) const;

        RealT pmech_{ZERO<RealT>};
        RealT gate_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT db1pu_{ZERO<RealT>};
        RealT Err_{ZERO<RealT>};
        RealT Td_{static_cast<RealT>(0.05)};
        RealT Ki_{static_cast<RealT>(0.25)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Kd_{static_cast<RealT>(0.3)};
        RealT Kp_{static_cast<RealT>(1.8)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Tt_{ZERO<RealT>};
        RealT Kg_{static_cast<RealT>(2.0)};
        RealT Tp_{static_cast<RealT>(0.05)};
        RealT Velopen_{static_cast<RealT>(0.2)};
        RealT Velclose_{static_cast<RealT>(-0.2)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};
        RealT db2pu_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Pgv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Pgv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Pgv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Pgv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Pgv5_{ZERO<RealT>};
        RealT Aturb_{static_cast<RealT>(-1.0)};
        RealT Bturb_{static_cast<RealT>(0.5)};
        RealT Tturb_{ONE<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT pelec_on_{ZERO<RealT>};
        RealT curve_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

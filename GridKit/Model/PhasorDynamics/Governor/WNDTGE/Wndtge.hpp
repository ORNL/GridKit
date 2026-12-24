/**
 * @file Wndtge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WNDTGE governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WNDTGE/WndtgeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Wndtge`.
      enum class WndtgeInternalVariables : size_t
      {
        THETA,    ///< \f$\theta\f$ Blade pitch angle
        XP,       ///< \f$x_p\f$ Pitch-control integrator
        XT,       ///< \f$x_T\f$ Torque-control integrator (component base)
        XC,       ///< \f$x_c\f$ Pitch-compensation integrator
        PO,       ///< \f$P_\mathrm{o}\f$ Power order before the rate limit (component base)
        WREF,     ///< \f$\omega_\mathrm{ref}\f$ Speed reference
        OMEGAT,   ///< \f$\omega_t\f$ Turbine speed
        TWIST,    ///< \f$\theta_\mathrm{shaft}\f$ Shaft angle
        OMEGAG,   ///< \f$\omega_g\f$ Generator speed
        XW,       ///< \f$x_w\f$ Washout state (component base)
        RATIO,    ///< \f$\lambda\f$ Tip speed ratio
        PMECH,    ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
        THETAREF, ///< \f$\theta_\mathrm{cmd}\f$ Pitch command
        PORD,     ///< \f$P_\mathrm{ord}\f$ Active-power order (system base)
      };

      /// External variables of a `Wndtge`.
      enum class WndtgeExternalVariables : size_t
      {
        PELEC, ///< \f$P_\mathrm{e}\f$ Electrical power on system base
        PDBR,  ///< \f$P_\mathrm{dbr}\f$ Power of the dynamic braking resistor on system base
        VWIND, ///< \f$v_w\f$ Wind speed
      };

      enum class WndtgeCouplingTerms : size_t
      {
      };

      /**
       * @brief GE wind-turbine model with wind power, rotor, pitch control and torque control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wndtge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename WndtgeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wndtge, WndtgeData>;

        static constexpr auto THETA    = static_cast<size_t>(WndtgeInternalVariables::THETA);
        static constexpr auto XP       = static_cast<size_t>(WndtgeInternalVariables::XP);
        static constexpr auto XT       = static_cast<size_t>(WndtgeInternalVariables::XT);
        static constexpr auto XC       = static_cast<size_t>(WndtgeInternalVariables::XC);
        static constexpr auto PO       = static_cast<size_t>(WndtgeInternalVariables::PO);
        static constexpr auto WREF     = static_cast<size_t>(WndtgeInternalVariables::WREF);
        static constexpr auto OMEGAT   = static_cast<size_t>(WndtgeInternalVariables::OMEGAT);
        static constexpr auto TWIST    = static_cast<size_t>(WndtgeInternalVariables::TWIST);
        static constexpr auto OMEGAG   = static_cast<size_t>(WndtgeInternalVariables::OMEGAG);
        static constexpr auto XW       = static_cast<size_t>(WndtgeInternalVariables::XW);
        static constexpr auto RATIO    = static_cast<size_t>(WndtgeInternalVariables::RATIO);
        static constexpr auto PMECH    = static_cast<size_t>(WndtgeInternalVariables::PMECH);
        static constexpr auto THETAREF = static_cast<size_t>(WndtgeInternalVariables::THETAREF);
        static constexpr auto PORD     = static_cast<size_t>(WndtgeInternalVariables::PORD);

        static constexpr auto PELEC = static_cast<size_t>(WndtgeExternalVariables::PELEC);
        static constexpr auto PDBR  = static_cast<size_t>(WndtgeExternalVariables::PDBR);
        static constexpr auto VWIND = static_cast<size_t>(WndtgeExternalVariables::VWIND);

      public:
        static constexpr const auto& manifest = WNDTGE_MANIFEST;

        explicit Wndtge(const ModelDataT& data);
        ~Wndtge() override;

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

        /// Evaluate the wind power coefficient.
        __attribute__((always_inline)) inline ScalarT powerCoefficient(ScalarT ratio, ScalarT theta) const;

        RealT pord_{ZERO<RealT>};
        RealT speedt_{ZERO<RealT>};
        RealT speedg_{ZERO<RealT>};
        RealT theta_{ZERO<RealT>};
        RealT pelec_{ZERO<RealT>};
        RealT pdbr_{ZERO<RealT>};
        RealT vwind_{ZERO<RealT>};
        RealT Usize_{static_cast<RealT>(1.5)};
        RealT Spdwl_{static_cast<RealT>(14.0)};
        RealT Tp_{static_cast<RealT>(0.3)};
        RealT Tpc_{static_cast<RealT>(0.05)};
        RealT Kpp_{static_cast<RealT>(150.0)};
        RealT Kip_{static_cast<RealT>(25.0)};
        RealT Kptrq_{static_cast<RealT>(3.0)};
        RealT Kitrq_{static_cast<RealT>(0.6)};
        RealT Kpc_{static_cast<RealT>(3.0)};
        RealT Kic_{static_cast<RealT>(30.0)};
        RealT PIMax_{static_cast<RealT>(27.0)};
        RealT PIMin_{ZERO<RealT>};
        RealT PIRat_{static_cast<RealT>(10.0)};
        RealT PWmax_{static_cast<RealT>(1.12)};
        RealT PWmin_{static_cast<RealT>(0.04)};
        RealT PWrat_{static_cast<RealT>(0.45)};
        RealT H_{static_cast<RealT>(4.33)};
        IdxT  Nmass_{2};
        RealT Hg_{static_cast<RealT>(0.62)};
        RealT Ktg_{static_cast<RealT>(1.11)};
        RealT Dtg_{static_cast<RealT>(1.5)};
        RealT Wbase_{static_cast<RealT>(125.66)};
        RealT Tw_{ONE<RealT>};
        IdxT  Apcflg_{0};
        RealT Tpav_{static_cast<RealT>(0.15)};
        RealT Pa_{ONE<RealT>};
        RealT Pbc_{static_cast<RealT>(0.95)};
        RealT Pd_{static_cast<RealT>(0.4)};
        RealT Fa_{static_cast<RealT>(0.96)};
        RealT Fb_{static_cast<RealT>(0.996)};
        RealT Fc_{static_cast<RealT>(1.004)};
        RealT Fd_{static_cast<RealT>(1.04)};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{static_cast<RealT>(0.2)};
        RealT Kwi_{ZERO<RealT>};
        RealT dbwi_{static_cast<RealT>(0.0025)};
        RealT Tlpwi_{ONE<RealT>};
        RealT Twowi_{static_cast<RealT>(5.5)};
        RealT urlwi_{static_cast<RealT>(0.1)};
        RealT drlwi_{static_cast<RealT>(-1.0)};
        RealT Pmxwi_{static_cast<RealT>(0.1)};
        RealT Pmnwi_{ZERO<RealT>};
        IdxT  wfflg_{0};
        RealT Td1_{static_cast<RealT>(0.15)};
        RealT Tpset_{static_cast<RealT>(5.0)};

        /// Derived from the parameters and the initial operating point
        RealT two_mass_{ZERO<RealT>};
        RealT gain_gen_{ZERO<RealT>};
        RealT rotor_{ZERO<RealT>};
        RealT Kb_{ZERO<RealT>};
        RealT pstl_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

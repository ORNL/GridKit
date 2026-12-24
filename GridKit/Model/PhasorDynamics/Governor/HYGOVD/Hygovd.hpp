/**
 * @file Hygovd.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the HYGOVD governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOVD/HygovdData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Hygovd`.
      enum class HygovdInternalVariables : size_t
      {
        XN,    ///< \f$x_\mathrm{n}\f$ Speed lead-lag state
        XF,    ///< \f$x_\mathrm{f}\f$ Governor error filter output (component base)
        C,     ///< \f$c\f$ Desired gate position (component base)
        G,     ///< \f$g\f$ Gate position (component base)
        Q,     ///< \f$q\f$ Turbine flow (component base)
        PGV,   ///< \f$P_\mathrm{GV}\f$ Gate-curve power (component base)
        HEAD,  ///< \f$H\f$ Turbine head (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Hygovd`.
      enum class HygovdExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class HygovdCouplingTerms : size_t
      {
      };

      /**
       * @brief Hydro turbine-governor model with a speed deadband, temporary droop and a nonlinear penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Hygovd : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename HygovdData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Hygovd, HygovdData>;

        static constexpr auto XN    = static_cast<size_t>(HygovdInternalVariables::XN);
        static constexpr auto XF    = static_cast<size_t>(HygovdInternalVariables::XF);
        static constexpr auto C     = static_cast<size_t>(HygovdInternalVariables::C);
        static constexpr auto G     = static_cast<size_t>(HygovdInternalVariables::G);
        static constexpr auto Q     = static_cast<size_t>(HygovdInternalVariables::Q);
        static constexpr auto PGV   = static_cast<size_t>(HygovdInternalVariables::PGV);
        static constexpr auto HEAD  = static_cast<size_t>(HygovdInternalVariables::HEAD);
        static constexpr auto PMECH = static_cast<size_t>(HygovdInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(HygovdExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(HygovdExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(HygovdExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = HYGOVD_MANIFEST;

        explicit Hygovd(const ModelDataT& data);
        ~Hygovd() override;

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
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT Rperm_{static_cast<RealT>(0.04)};
        RealT Rtemp_{static_cast<RealT>(0.3)};
        RealT Tr_{static_cast<RealT>(5.0)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Tg_{static_cast<RealT>(0.5)};
        RealT Velm_{static_cast<RealT>(0.2)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT Tw_{ONE<RealT>};
        RealT At_{static_cast<RealT>(1.2)};
        RealT Dturb_{static_cast<RealT>(0.5)};
        RealT Qnl_{static_cast<RealT>(0.05)};
        RealT Tn_{ZERO<RealT>};
        RealT Tnp_{ZERO<RealT>};
        RealT db1_{ZERO<RealT>};
        RealT db2_{ZERO<RealT>};
        RealT Hdam_{ONE<RealT>};
        RealT Gv0_{ZERO<RealT>};
        RealT Gv1_{ZERO<RealT>};
        RealT Gv2_{ZERO<RealT>};
        RealT Gv3_{ZERO<RealT>};
        RealT Gv4_{ZERO<RealT>};
        RealT Gv5_{ZERO<RealT>};
        RealT Pgv0_{ZERO<RealT>};
        RealT Pgv1_{ZERO<RealT>};
        RealT Pgv2_{ZERO<RealT>};
        RealT Pgv3_{ZERO<RealT>};
        RealT Pgv4_{ZERO<RealT>};
        RealT Pgv5_{ZERO<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT rise_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

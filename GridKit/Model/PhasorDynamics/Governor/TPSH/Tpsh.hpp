/**
 * @file Tpsh.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TPSH governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TPSH/TpshData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tpsh`.
      enum class TpshInternalVariables : size_t
      {
        XF, ///< \f$x_\mathrm{f}\f$ Governor error filter output
        C,  ///< \f$c\f$ Desired turbine gate position
        GT, ///< \f$g_\mathrm{t}\f$ Turbine gate position
        GP, ///< \f$g_\mathrm{p}\f$ Pump gate position
        QT, ///< \f$q_\mathrm{t}\f$ Turbine flow (component base)
        QP, ///< \f$q_\mathrm{p}\f$ Pump flow (component base)
      };

      /// External variables of a `Tpsh`.
      enum class TpshExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Power order of the unit on system base
        KD,    ///< \f$K_d\f$ Distribution coefficient
        VELM,  ///< \f$V_\mathrm{elm}\f$ Maximum gate velocity
      };

      /// Coupling terms of a `Tpsh`.
      enum class TpshCouplingTerms : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power output
      };

      /**
       * @brief TPSH is the turbine-governor model of a ternary pumped storage hydro unit, a turbine and a pump on one shaft with a shared penstock.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tpsh : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename TpshData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tpsh, TpshData>;

        static constexpr auto XF = static_cast<size_t>(TpshInternalVariables::XF);
        static constexpr auto C  = static_cast<size_t>(TpshInternalVariables::C);
        static constexpr auto GT = static_cast<size_t>(TpshInternalVariables::GT);
        static constexpr auto GP = static_cast<size_t>(TpshInternalVariables::GP);
        static constexpr auto QT = static_cast<size_t>(TpshInternalVariables::QT);
        static constexpr auto QP = static_cast<size_t>(TpshInternalVariables::QP);

        static constexpr auto OMEGA = static_cast<size_t>(TpshExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(TpshExternalVariables::PREF);
        static constexpr auto KD    = static_cast<size_t>(TpshExternalVariables::KD);
        static constexpr auto VELM  = static_cast<size_t>(TpshExternalVariables::VELM);

        static constexpr auto PMECH = static_cast<size_t>(TpshCouplingTerms::PMECH);

      public:
        static constexpr const auto& manifest = TPSH_MANIFEST;

        explicit Tpsh(const ModelDataT& data);
        ~Tpsh() override;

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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline ScalarT speedError(ScalarT omega) const;
        __attribute__((always_inline)) inline ScalarT gateOrder(ScalarT order) const;
        __attribute__((always_inline)) inline ScalarT head(ScalarT q, ScalarT g) const;
        __attribute__((always_inline)) inline ScalarT turbinePower(ScalarT q, ScalarT g, ScalarT omega) const;
        __attribute__((always_inline)) inline ScalarT pumpPower(ScalarT q, ScalarT g, ScalarT omega) const;

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT kd_{ZERO<RealT>};
        RealT velm_{static_cast<RealT>(0.05)};
        RealT Tg_{static_cast<RealT>(0.5)};
        RealT Tw11_{static_cast<RealT>(1.17)};
        RealT Tw12_{ZERO<RealT>};
        RealT Tw22_{static_cast<RealT>(-1.17)};
        RealT Tw21_{ZERO<RealT>};
        RealT At_{static_cast<RealT>(1.48)};
        RealT Dturb_{static_cast<RealT>(0.3)};
        RealT qNL_{static_cast<RealT>(0.1)};
        RealT H0_{ONE<RealT>};
        RealT R_{static_cast<RealT>(0.04)};
        RealT r_{static_cast<RealT>(0.31)};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT Tr_{static_cast<RealT>(6.88)};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT db1_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT gain_{ZERO<RealT>};
        RealT det_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

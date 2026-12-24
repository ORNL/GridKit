/**
 * @file Tgov1d.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TGOV1D governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV1D/Tgov1dData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov1d`.
      enum class Tgov1dInternalVariables : size_t
      {
        XTURB, ///< \f$x_\mathrm{turb}\f$ Turbine lead-lag state (component base)
        PV,    ///< \f$P_\mathrm{v}\f$ Valve position (component base)
      };

      /// External variables of a `Tgov1d`.
      enum class Tgov1dExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Governor reference on system base
      };

      enum class Tgov1dCouplingTerms : size_t
      {
        PMECH,
      };

      /**
       * @brief Steam turbine-governor model with a speed deadband.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tgov1d : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Tgov1dData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tgov1d, Tgov1dData>;

        static constexpr auto XTURB = static_cast<size_t>(Tgov1dInternalVariables::XTURB);
        static constexpr auto PV    = static_cast<size_t>(Tgov1dInternalVariables::PV);

        static constexpr auto OMEGA = static_cast<size_t>(Tgov1dExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Tgov1dExternalVariables::PREF);

        static constexpr auto PMECH = static_cast<size_t>(Tgov1dCouplingTerms::PMECH);

      public:
        static constexpr const auto& manifest = TGOV1D_MANIFEST;

        explicit Tgov1d(const ModelDataT& data);
        ~Tgov1d() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT Trate_{static_cast<RealT>(100.0)};
        RealT R_{static_cast<RealT>(0.05)};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT T2_{static_cast<RealT>(2.5)};
        RealT T3_{static_cast<RealT>(7.5)};
        RealT Pvmax_{ONE<RealT>};
        RealT Pvmin_{ZERO<RealT>};
        RealT Dt_{ZERO<RealT>};
        RealT dbH_{ZERO<RealT>};
        RealT dbL_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

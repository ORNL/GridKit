/**
 * @file Degov.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DEGOV governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/DEGOV/DegovData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Degov`.
      enum class DegovInternalVariables : size_t
      {
        X1,    ///< \f$x_1\f$ Control-box output state
        X2,    ///< \f$x_2\f$ Control-box rate state
        X3,    ///< \f$x_3\f$ Actuator lead-lag state
        X4,    ///< \f$x_4\f$ Actuator servo state
        TQ,    ///< \f$T_\mathrm{q}\f$ Engine torque (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Degov`.
      enum class DegovExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
      };

      enum class DegovCouplingTerms : size_t
      {
      };

      /**
       * @brief Woodward diesel governor model with isochronous speed control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Degov : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename DegovData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Degov, DegovData>;

        static constexpr auto X1    = static_cast<size_t>(DegovInternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(DegovInternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(DegovInternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(DegovInternalVariables::X4);
        static constexpr auto TQ    = static_cast<size_t>(DegovInternalVariables::TQ);
        static constexpr auto PMECH = static_cast<size_t>(DegovInternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(DegovExternalVariables::OMEGA);

      public:
        static constexpr const auto& manifest = DEGOV_MANIFEST;

        explicit Degov(const ModelDataT& data);
        ~Degov() override;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT T1_{static_cast<RealT>(0.01)};
        RealT T2_{static_cast<RealT>(0.02)};
        RealT T3_{static_cast<RealT>(0.2)};
        RealT K_{static_cast<RealT>(40.0)};
        RealT T4_{static_cast<RealT>(0.25)};
        RealT T5_{static_cast<RealT>(0.009)};
        RealT T6_{static_cast<RealT>(0.0384)};
        RealT Td_{ZERO<RealT>};
        RealT Tmax_{static_cast<RealT>(1.1)};
        RealT Tmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT lead_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

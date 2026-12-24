/**
 * @file Stab1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the STAB1 stabilizer model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Stabilizer/STAB1/Stab1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      /// Internal variables of a `Stab1`.
      enum class Stab1InternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Washout state
        X2,  ///< \f$x_2\f$ First lead-lag state
        X3,  ///< \f$x_3\f$ Second lead-lag state
        VSS, ///< \f$V_\mathrm{ss}\f$ Limited stabilizer signal
      };

      /// External variables of a `Stab1`.
      enum class Stab1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
      };

      enum class Stab1CouplingTerms : size_t
      {
      };

      /**
       * @brief Speed-sensitive stabilizer model with a washout and two lead-lags.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Stab1 : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Stab1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Stab1, Stab1Data>;

        static constexpr auto X1  = static_cast<size_t>(Stab1InternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(Stab1InternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(Stab1InternalVariables::X3);
        static constexpr auto VSS = static_cast<size_t>(Stab1InternalVariables::VSS);

        static constexpr auto OMEGA = static_cast<size_t>(Stab1ExternalVariables::OMEGA);

      public:
        static constexpr const auto& manifest = STAB1_MANIFEST;

        explicit Stab1(const ModelDataT& data);
        ~Stab1() override;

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

        RealT output_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT K_T_{static_cast<RealT>(2.0)};
        RealT T_{static_cast<RealT>(10.0)};
        RealT T1_T3_{static_cast<RealT>(6.0)};
        RealT T3_{static_cast<RealT>(0.025)};
        RealT T2_T4_{static_cast<RealT>(6.0)};
        RealT T4_{static_cast<RealT>(0.025)};
        RealT Hlim_{static_cast<RealT>(0.1)};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit

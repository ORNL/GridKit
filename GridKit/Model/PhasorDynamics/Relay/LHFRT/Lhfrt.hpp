/**
 * @file Lhfrt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LHFRT relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LHFRT/LhfrtData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Lhfrt`.
      enum class LhfrtInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ Normalized timer 1
        X2,  ///< \f$x_2\f$ Normalized timer 2
        X3,  ///< \f$x_3\f$ Normalized timer 3
        X4,  ///< \f$x_4\f$ Normalized timer 4
        X5,  ///< \f$x_5\f$ Normalized timer 5
        X6,  ///< \f$x_6\f$ Normalized timer 6
        X7,  ///< \f$x_7\f$ Normalized timer 7
        X8,  ///< \f$x_8\f$ Normalized timer 8
        X9,  ///< \f$x_9\f$ Normalized timer 9
        X10, ///< \f$x_10\f$ Normalized timer 10
        S,   ///< \f$s\f$ Trip command
      };

      /// External variables of a `Lhfrt`.
      enum class LhfrtExternalVariables : size_t
      {
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      };

      enum class LhfrtCouplingTerms : size_t
      {
      };

      /**
       * @brief LHFRT is a low and high frequency ride-through relay of a generator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Lhfrt : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename LhfrtData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Lhfrt, LhfrtData>;

        static constexpr auto X1  = static_cast<size_t>(LhfrtInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(LhfrtInternalVariables::X2);
        static constexpr auto X3  = static_cast<size_t>(LhfrtInternalVariables::X3);
        static constexpr auto X4  = static_cast<size_t>(LhfrtInternalVariables::X4);
        static constexpr auto X5  = static_cast<size_t>(LhfrtInternalVariables::X5);
        static constexpr auto X6  = static_cast<size_t>(LhfrtInternalVariables::X6);
        static constexpr auto X7  = static_cast<size_t>(LhfrtInternalVariables::X7);
        static constexpr auto X8  = static_cast<size_t>(LhfrtInternalVariables::X8);
        static constexpr auto X9  = static_cast<size_t>(LhfrtInternalVariables::X9);
        static constexpr auto X10 = static_cast<size_t>(LhfrtInternalVariables::X10);
        static constexpr auto S   = static_cast<size_t>(LhfrtInternalVariables::S);

        static constexpr auto FREQ = static_cast<size_t>(LhfrtExternalVariables::FREQ);

        static constexpr size_t STAGES = 10;

      public:
        static constexpr const auto& manifest = LHFRT_MANIFEST;

        explicit Lhfrt(const ModelDataT& data);
        ~Lhfrt() override;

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

        __attribute__((always_inline)) inline void    evaluateStage(size_t k, ScalarT u2, const ScalarT* y, const ScalarT* yp, ScalarT* f) const;
        __attribute__((always_inline)) inline ScalarT alarm(const ScalarT* y) const;

        RealT                     trip_{ZERO<RealT>};
        RealT                     freq_{ONE<RealT>};
        RealT                     Fref_{static_cast<RealT>(60.0)};
        std::array<RealT, STAGES> dftrp_{5.0, 0.5, -0.7, -3.0, -10.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<RealT, STAGES> dttrp_{0.1, 180.0, 180.0, 1.0, 0.1, 1.0, 1.0, 1.0, 1.0, 1.0};
        IdxT                      Alarm_{0};

        /// Derived from the parameters and the initial operating point
        RealT                     trips_{ZERO<RealT>};
        std::array<RealT, STAGES> enabled_{};
        std::array<RealT, STAGES> pickup_{};
        std::array<RealT, STAGES> gain_{};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Lsdt9.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LSDT9 relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT9/Lsdt9Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Lsdt9`.
      enum class Lsdt9InternalVariables : size_t
      {
        FFILT, ///< \f$f_\mathrm{filt}\f$ Filtered frequency
        X1,    ///< \f$x_1\f$ Normalized timer 1
        X2,    ///< \f$x_2\f$ Normalized timer 2
        X3,    ///< \f$x_3\f$ Normalized timer 3
        X4,    ///< \f$x_4\f$ Normalized timer 4
        X5,    ///< \f$x_5\f$ Normalized timer 5
        X6,    ///< \f$x_6\f$ Normalized timer 6
        X7,    ///< \f$x_7\f$ Normalized timer 7
        X8,    ///< \f$x_8\f$ Normalized timer 8
        X9,    ///< \f$x_9\f$ Normalized timer 9
        S1,    ///< \f$s_1\f$ Trip command 1
        S2,    ///< \f$s_2\f$ Trip command 2
        S3,    ///< \f$s_3\f$ Trip command 3
        S4,    ///< \f$s_4\f$ Trip command 4
        S5,    ///< \f$s_5\f$ Trip command 5
        S6,    ///< \f$s_6\f$ Trip command 6
        S7,    ///< \f$s_7\f$ Trip command 7
        S8,    ///< \f$s_8\f$ Trip command 8
        S9,    ///< \f$s_9\f$ Trip command 9
      };

      /// External variables of a `Lsdt9`.
      enum class Lsdt9ExternalVariables : size_t
      {
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
      };

      /// Coupling terms of a `Lsdt9`.
      enum class Lsdt9CouplingTerms : size_t
      {
        SHED, ///< \f$\phi_\mathrm{shed}\f$ Fraction of the load disconnected
      };

      /**
       * @brief LSDT9 is a definite-time underfrequency load shedding relay with nine stages.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Lsdt9 : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Lsdt9Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Lsdt9, Lsdt9Data>;

        static constexpr auto FFILT = static_cast<size_t>(Lsdt9InternalVariables::FFILT);
        static constexpr auto X1    = static_cast<size_t>(Lsdt9InternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(Lsdt9InternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(Lsdt9InternalVariables::X3);
        static constexpr auto X4    = static_cast<size_t>(Lsdt9InternalVariables::X4);
        static constexpr auto X5    = static_cast<size_t>(Lsdt9InternalVariables::X5);
        static constexpr auto X6    = static_cast<size_t>(Lsdt9InternalVariables::X6);
        static constexpr auto X7    = static_cast<size_t>(Lsdt9InternalVariables::X7);
        static constexpr auto X8    = static_cast<size_t>(Lsdt9InternalVariables::X8);
        static constexpr auto X9    = static_cast<size_t>(Lsdt9InternalVariables::X9);
        static constexpr auto S1    = static_cast<size_t>(Lsdt9InternalVariables::S1);
        static constexpr auto S2    = static_cast<size_t>(Lsdt9InternalVariables::S2);
        static constexpr auto S3    = static_cast<size_t>(Lsdt9InternalVariables::S3);
        static constexpr auto S4    = static_cast<size_t>(Lsdt9InternalVariables::S4);
        static constexpr auto S5    = static_cast<size_t>(Lsdt9InternalVariables::S5);
        static constexpr auto S6    = static_cast<size_t>(Lsdt9InternalVariables::S6);
        static constexpr auto S7    = static_cast<size_t>(Lsdt9InternalVariables::S7);
        static constexpr auto S8    = static_cast<size_t>(Lsdt9InternalVariables::S8);
        static constexpr auto S9    = static_cast<size_t>(Lsdt9InternalVariables::S9);

        static constexpr auto FREQ = static_cast<size_t>(Lsdt9ExternalVariables::FREQ);

        static constexpr auto SHED = static_cast<size_t>(Lsdt9CouplingTerms::SHED);

        static constexpr size_t STAGES = 9;

      public:
        static constexpr const auto& manifest = LSDT9_MANIFEST;

        explicit Lsdt9(const ModelDataT& data);
        ~Lsdt9() override;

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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(const ScalarT* y, ScalarT* h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline void evaluateStage(size_t k, const ScalarT* y, const ScalarT* yp, ScalarT* f) const;

        RealT                     shed_{ZERO<RealT>};
        RealT                     freq_{ONE<RealT>};
        RealT                     Tfilter_{static_cast<RealT>(0.05)};
        RealT                     tres_{static_cast<RealT>(0.05)};
        std::array<RealT, STAGES> f_{59.5, 59.3, 59.1, 58.9, 58.7, 58.5, 58.3, 58.1, 57.9};
        std::array<RealT, STAGES> t_{0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1};
        std::array<RealT, STAGES> tcb_{0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1};
        std::array<RealT, STAGES> frac_{0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05, 0.05};

        /// Derived from the parameters and the initial operating point
        std::array<RealT, STAGES> enabled_{};
        std::array<RealT, STAGES> pickup_{};
        std::array<RealT, STAGES> gain_{};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

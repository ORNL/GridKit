/**
 * @file Tlin1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the TLIN1 relay model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TLIN1/Tlin1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Tlin1`.
      enum class Tlin1InternalVariables : size_t
      {
        UFILT, ///< \f$u_\mathrm{filt}\f$ Filtered voltage or frequency
        X,     ///< \f$x\f$ Normalized timer
        S,     ///< \f$s\f$ Trip command
      };

      /// External variables of a `Tlin1`.
      enum class Tlin1ExternalVariables : size_t
      {
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
        VR,   ///< \f$V_r\f$ Terminal voltage, real component
        VI,   ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      enum class Tlin1CouplingTerms : size_t
      {
      };

      /**
       * @brief TLIN1 is a definite-time underfrequency or undervoltage relay that trips a line.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Tlin1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Tlin1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Tlin1, Tlin1Data>;

        static constexpr auto UFILT = static_cast<size_t>(Tlin1InternalVariables::UFILT);
        static constexpr auto X     = static_cast<size_t>(Tlin1InternalVariables::X);
        static constexpr auto S     = static_cast<size_t>(Tlin1InternalVariables::S);

        static constexpr auto FREQ = static_cast<size_t>(Tlin1ExternalVariables::FREQ);
        static constexpr auto VR   = static_cast<size_t>(Tlin1ExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(Tlin1ExternalVariables::VI);

      public:
        static constexpr const auto& manifest = TLIN1_MANIFEST;

        explicit Tlin1(const ModelDataT& data);
        ~Tlin1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

        BusPortsT& getBusPorts()
        {
          return bus_ports_;
        }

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

        __attribute__((always_inline)) inline ScalarT measured(ScalarT vr, ScalarT vi, ScalarT freq) const;

        RealT trip_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        IdxT  Input_{1};
        IdxT  Flag_{0};
        RealT Tf_{static_cast<RealT>(0.05)};
        RealT V1_{static_cast<RealT>(0.8)};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT Tcb1_{static_cast<RealT>(0.05)};

        /// Derived from the parameters and the initial operating point
        RealT s_voltage_{ZERO<RealT>};
        RealT gain_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

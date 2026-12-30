/**
 * @file Lsdt2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the LSDT2 relay model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LSDT2/Lsdt2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      /// Internal variables of a `Lsdt2`.
      enum class Lsdt2InternalVariables : size_t
      {
        VFILT, ///< \f$V_\mathrm{filt}\f$ Filtered voltage
        X1,    ///< \f$x_1\f$ Normalized timer 1
        X2,    ///< \f$x_2\f$ Normalized timer 2
        X3,    ///< \f$x_3\f$ Normalized timer 3
        S1,    ///< \f$s_1\f$ Trip command 1
        S2,    ///< \f$s_2\f$ Trip command 2
        S3,    ///< \f$s_3\f$ Trip command 3
      };

      /// External variables of a `Lsdt2`.
      enum class Lsdt2ExternalVariables : size_t
      {
        VR, ///< \f$V_r\f$ Terminal voltage, real component
        VI, ///< \f$V_i\f$ Terminal voltage, imaginary component
      };

      /// Coupling terms of a `Lsdt2`.
      enum class Lsdt2CouplingTerms : size_t
      {
        SHED, ///< \f$\phi_\mathrm{shed}\f$ Fraction of the load disconnected
      };

      /**
       * @brief LSDT2 is a definite-time undervoltage load shedding relay with three stages.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Lsdt2 : public Component<scalar_type, index_type>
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

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Lsdt2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Lsdt2, Lsdt2Data>;

        static constexpr auto VFILT = static_cast<size_t>(Lsdt2InternalVariables::VFILT);
        static constexpr auto X1    = static_cast<size_t>(Lsdt2InternalVariables::X1);
        static constexpr auto X2    = static_cast<size_t>(Lsdt2InternalVariables::X2);
        static constexpr auto X3    = static_cast<size_t>(Lsdt2InternalVariables::X3);
        static constexpr auto S1    = static_cast<size_t>(Lsdt2InternalVariables::S1);
        static constexpr auto S2    = static_cast<size_t>(Lsdt2InternalVariables::S2);
        static constexpr auto S3    = static_cast<size_t>(Lsdt2InternalVariables::S3);

        static constexpr auto VR = static_cast<size_t>(Lsdt2ExternalVariables::VR);
        static constexpr auto VI = static_cast<size_t>(Lsdt2ExternalVariables::VI);

        static constexpr auto SHED = static_cast<size_t>(Lsdt2CouplingTerms::SHED);

        static constexpr size_t STAGES = 3;

      public:
        static constexpr const auto& manifest = LSDT2_MANIFEST;

        explicit Lsdt2(const ModelDataT& data);
        ~Lsdt2() override;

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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(const ScalarT* y, ScalarT* h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        __attribute__((always_inline)) inline void    evaluateStage(size_t k, const ScalarT* y, const ScalarT* yp, ScalarT* f) const;
        __attribute__((always_inline)) inline ScalarT voltage(ScalarT vr, ScalarT vi) const;

        RealT                     shed_{ZERO<RealT>};
        IdxT                      VoltageMode_{1};
        RealT                     Tfilter_{static_cast<RealT>(0.05)};
        RealT                     tres_{static_cast<RealT>(0.05)};
        std::array<RealT, STAGES> v_{0.9, 0.88, 0.86};
        std::array<RealT, STAGES> t_{3.0, 5.0, 8.0};
        std::array<RealT, STAGES> tb_{0.1, 0.1, 0.1};
        std::array<RealT, STAGES> frac_{0.05, 0.05, 0.05};

        /// Derived from the parameters and the initial operating point
        RealT                     absolute_{ZERO<RealT>};
        std::array<RealT, STAGES> enabled_{};
        std::array<RealT, STAGES> pickup_{};
        std::array<RealT, STAGES> gain_{};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit

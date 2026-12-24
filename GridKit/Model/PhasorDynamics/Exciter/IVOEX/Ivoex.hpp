/**
 * @file Ivoex.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IVOEX exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IVOEX/IvoexData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ivoex`.
      enum class IvoexInternalVariables : size_t
      {
        X1,  ///< \f$x_1\f$ First stage state
        X3,  ///< \f$x_3\f$ Second stage state
        X5,  ///< \f$x_5\f$ Third stage state
        EV,  ///< \f$e_V\f$ Voltage error
        V1,  ///< \f$V_1\f$ First stage output
        V3,  ///< \f$V_3\f$ Second stage output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ivoex`.
      enum class IvoexExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VR,
        VI,
      };

      enum class IvoexCouplingTerms : size_t
      {
      };

      /**
       * @brief IVO excitation-system model with three gain and lead-lag stages.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ivoex : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename IvoexData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ivoex, IvoexData>;

        static constexpr auto X1  = static_cast<size_t>(IvoexInternalVariables::X1);
        static constexpr auto X3  = static_cast<size_t>(IvoexInternalVariables::X3);
        static constexpr auto X5  = static_cast<size_t>(IvoexInternalVariables::X5);
        static constexpr auto EV  = static_cast<size_t>(IvoexInternalVariables::EV);
        static constexpr auto V1  = static_cast<size_t>(IvoexInternalVariables::V1);
        static constexpr auto V3  = static_cast<size_t>(IvoexInternalVariables::V3);
        static constexpr auto EFD = static_cast<size_t>(IvoexInternalVariables::EFD);

        static constexpr auto VREF = static_cast<size_t>(IvoexExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(IvoexExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(IvoexExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(IvoexExternalVariables::VOEL);
        static constexpr auto VR   = static_cast<size_t>(IvoexExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(IvoexExternalVariables::VI);

      public:
        static constexpr const auto& manifest = IVOEX_MANIFEST;

        explicit Ivoex(const ModelDataT& data);
        ~Ivoex() override;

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

        RealT efd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT K1_{static_cast<RealT>(20.0)};
        RealT A1_{ONE<RealT>};
        RealT A2_{ONE<RealT>};
        RealT T1_{ONE<RealT>};
        RealT T2_{static_cast<RealT>(10.0)};
        RealT Max1_{static_cast<RealT>(0.8)};
        RealT Min1_{static_cast<RealT>(-0.8)};
        RealT K3_{ONE<RealT>};
        RealT A3_{ONE<RealT>};
        RealT A4_{ONE<RealT>};
        RealT T3_{static_cast<RealT>(0.1)};
        RealT T4_{static_cast<RealT>(0.05)};
        RealT Max3_{ONE<RealT>};
        RealT Min3_{static_cast<RealT>(-1.0)};
        RealT K5_{static_cast<RealT>(10.0)};
        RealT A5_{ONE<RealT>};
        RealT A6_{ONE<RealT>};
        RealT T5_{ZERO<RealT>};
        RealT T6_{static_cast<RealT>(0.02)};
        RealT Max5_{static_cast<RealT>(6.0)};
        RealT Min5_{static_cast<RealT>(-5.0)};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

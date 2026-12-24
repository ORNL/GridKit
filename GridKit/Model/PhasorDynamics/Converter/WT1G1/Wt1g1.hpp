/**
 * @file Wt1g1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT1G1 induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT1G1/Wt1g1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Wt1g1`.
      enum class Wt1g1InternalVariables : size_t
      {
        EPR, ///< \f$E'_r\f$ Transient voltage, real component
        EPI, ///< \f$E'_i\f$ Transient voltage, imaginary component
        EKR, ///< \f$E_{\mathrm{k},r}\f$ Second cage voltage, real component
        EKI, ///< \f$E_{\mathrm{k},i}\f$ Second cage voltage, imaginary component
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Wt1g1`.
      enum class Wt1g1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        VR,
        VI,
      };

      enum class Wt1g1CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Single- or double-cage induction generator model with rotor flux transients.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt1g1 : public Component<scalar_type, index_type>
      {
        using Component<scalar_type, index_type>::size_;
        using Component<scalar_type, index_type>::w_size_;
        using Component<scalar_type, index_type>::h_size_;
        using Component<scalar_type, index_type>::y_;
        using Component<scalar_type, index_type>::yp_;
        using Component<scalar_type, index_type>::w_;
        using Component<scalar_type, index_type>::h_;
        using Component<scalar_type, index_type>::tag_;
        using Component<scalar_type, index_type>::y_indices_;
        using Component<scalar_type, index_type>::w_indices_;
        using Component<scalar_type, index_type>::h_indices_;
        using Component<scalar_type, index_type>::freq_system_base_;
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Wt1g1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt1g1, Wt1g1Data>;

        static constexpr auto EPR  = static_cast<size_t>(Wt1g1InternalVariables::EPR);
        static constexpr auto EPI  = static_cast<size_t>(Wt1g1InternalVariables::EPI);
        static constexpr auto EKR  = static_cast<size_t>(Wt1g1InternalVariables::EKR);
        static constexpr auto EKI  = static_cast<size_t>(Wt1g1InternalVariables::EKI);
        static constexpr auto Y_IR = static_cast<size_t>(Wt1g1InternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Wt1g1InternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Wt1g1InternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Wt1g1InternalVariables::QBR);

        static constexpr auto OMEGA = static_cast<size_t>(Wt1g1ExternalVariables::OMEGA);
        static constexpr auto VR    = static_cast<size_t>(Wt1g1ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Wt1g1ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Wt1g1CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Wt1g1CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = WT1G1_MANIFEST;

        explicit Wt1g1(const ModelDataT& data);
        ~Wt1g1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        void scatter() override final;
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

        __attribute__((always_inline)) inline int evaluateCouplingResidual(
            const ScalarT* y,
            const ScalarT* yp,
            const ScalarT* w,
            ScalarT*       h);

      private:
        void initializeParameters(const ModelDataT& data);
        void initializeMonitor();
        void setDerivedParameters();

        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT bsh_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tpo_{static_cast<RealT>(0.85)};
        RealT Tppo_{ZERO<RealT>};
        RealT Ls_{static_cast<RealT>(3.9)};
        RealT Lp_{static_cast<RealT>(0.18)};
        RealT Lpp_{ZERO<RealT>};
        RealT Ll_{static_cast<RealT>(0.1)};
        RealT E1_{ONE<RealT>};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT E2_{static_cast<RealT>(1.2)};
        RealT SE2_{static_cast<RealT>(0.18)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT dXp_{ZERO<RealT>};
        RealT dXs_{ZERO<RealT>};
        RealT Xs_{ZERO<RealT>};
        RealT Tk_{ZERO<RealT>};
        RealT c1_{ZERO<RealT>};
        RealT c2_{ZERO<RealT>};
        RealT g_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

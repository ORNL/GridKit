/**
 * @file Wt2g1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT2G1 induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G1/Wt2g1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Wt2g1`.
      enum class Wt2g1InternalVariables : size_t
      {
        EPR, ///< \f$E'_r\f$ Transient voltage, real component
        EPI, ///< \f$E'_i\f$ Transient voltage, imaginary component
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Wt2g1`.
      enum class Wt2g1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        REXT,  ///< \f$R_\mathrm{ext}\f$ External rotor resistance
        VR,
        VI,
      };

      enum class Wt2g1CouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Wound-rotor induction generator model with external rotor resistance.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt2g1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt2g1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt2g1, Wt2g1Data>;

        static constexpr auto EPR  = static_cast<size_t>(Wt2g1InternalVariables::EPR);
        static constexpr auto EPI  = static_cast<size_t>(Wt2g1InternalVariables::EPI);
        static constexpr auto Y_IR = static_cast<size_t>(Wt2g1InternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Wt2g1InternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Wt2g1InternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Wt2g1InternalVariables::QBR);

        static constexpr auto OMEGA = static_cast<size_t>(Wt2g1ExternalVariables::OMEGA);
        static constexpr auto REXT  = static_cast<size_t>(Wt2g1ExternalVariables::REXT);
        static constexpr auto VR    = static_cast<size_t>(Wt2g1ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Wt2g1ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Wt2g1CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Wt2g1CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = WT2G1_MANIFEST;

        explicit Wt2g1(const ModelDataT& data);
        ~Wt2g1() override;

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
        RealT rext_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Xa_{static_cast<RealT>(0.1)};
        RealT Xm_{static_cast<RealT>(3.8)};
        RealT X1_{static_cast<RealT>(0.08)};
        RealT R_Rot_Mach_{static_cast<RealT>(0.01)};
        RealT R_Rot_Max_{static_cast<RealT>(0.11)};
        RealT E1_{ONE<RealT>};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT E2_{static_cast<RealT>(1.2)};
        RealT SE2_{static_cast<RealT>(0.18)};
        RealT Power_Ref_1_{ZERO<RealT>};
        RealT Power_Ref_2_{static_cast<RealT>(0.25)};
        RealT Power_Ref_3_{static_cast<RealT>(0.5)};
        RealT Power_Ref_4_{static_cast<RealT>(0.75)};
        RealT Power_Ref_5_{ONE<RealT>};
        RealT Slip_1_{ZERO<RealT>};
        RealT Slip_2_{static_cast<RealT>(0.005)};
        RealT Slip_3_{static_cast<RealT>(0.012)};
        RealT Slip_4_{static_cast<RealT>(0.025)};
        RealT Slip_5_{static_cast<RealT>(0.045)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Xr_{ZERO<RealT>};
        RealT Xp_{ZERO<RealT>};
        RealT dX_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

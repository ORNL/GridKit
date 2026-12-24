/**
 * @file Wt2g.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT2G induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT2G/Wt2gData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Wt2g`.
      enum class Wt2gInternalVariables : size_t
      {
        EPR, ///< \f$E'_r\f$ Transient voltage, real component
        EPI, ///< \f$E'_i\f$ Transient voltage, imaginary component
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Wt2g`.
      enum class Wt2gExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        REXT,  ///< \f$R_\mathrm{ext}\f$ External rotor resistance
        VR,
        VI,
      };

      enum class Wt2gCouplingTerms : size_t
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
      class Wt2g : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt2gData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt2g, Wt2gData>;

        static constexpr auto EPR  = static_cast<size_t>(Wt2gInternalVariables::EPR);
        static constexpr auto EPI  = static_cast<size_t>(Wt2gInternalVariables::EPI);
        static constexpr auto Y_IR = static_cast<size_t>(Wt2gInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Wt2gInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Wt2gInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Wt2gInternalVariables::QBR);

        static constexpr auto OMEGA = static_cast<size_t>(Wt2gExternalVariables::OMEGA);
        static constexpr auto REXT  = static_cast<size_t>(Wt2gExternalVariables::REXT);
        static constexpr auto VR    = static_cast<size_t>(Wt2gExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Wt2gExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Wt2gCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Wt2gCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = WT2G_MANIFEST;

        explicit Wt2g(const ModelDataT& data);
        ~Wt2g() override;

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
        RealT Ls_{static_cast<RealT>(3.9)};
        RealT Lp_{static_cast<RealT>(0.18)};
        RealT Ll_{static_cast<RealT>(0.1)};
        RealT Ra_{ZERO<RealT>};
        RealT Tpo_{static_cast<RealT>(1.5)};
        RealT S1_{static_cast<RealT>(0.03)};
        RealT S12_{static_cast<RealT>(0.18)};
        RealT spdrot_{static_cast<RealT>(1.02)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT dX_{ZERO<RealT>};
        RealT Xr_{ZERO<RealT>};
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

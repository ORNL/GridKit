/**
 * @file Wt1g.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the WT1G induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT1G/Wt1gData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Wt1g`.
      enum class Wt1gInternalVariables : size_t
      {
        E1R, ///< \f$E_{1r}\f$ First cage flux voltage, real component
        E1I, ///< \f$E_{1i}\f$ First cage flux voltage, imaginary component
        E2R, ///< \f$E_{2r}\f$ Second cage flux voltage, real component
        E2I, ///< \f$E_{2i}\f$ Second cage flux voltage, imaginary component
        EMR, ///< \f$E_{\mathrm{m}r}\f$ Air-gap voltage, real component
        EMI, ///< \f$E_{\mathrm{m}i}\f$ Air-gap voltage, imaginary component
        IR,  ///< \f$I_r\f$ Terminal current, real component (system base)
        II,  ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR, ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR, ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Wt1g`.
      enum class Wt1gExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Generator speed deviation
        VR,
        VI,
      };

      enum class Wt1gCouplingTerms : size_t
      {
        IR,
        II,
      };

      /**
       * @brief Squirrel-cage induction generator model with rotor flux dynamics.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Wt1g : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Wt1gData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Wt1g, Wt1gData>;

        static constexpr auto E1R  = static_cast<size_t>(Wt1gInternalVariables::E1R);
        static constexpr auto E1I  = static_cast<size_t>(Wt1gInternalVariables::E1I);
        static constexpr auto E2R  = static_cast<size_t>(Wt1gInternalVariables::E2R);
        static constexpr auto E2I  = static_cast<size_t>(Wt1gInternalVariables::E2I);
        static constexpr auto EMR  = static_cast<size_t>(Wt1gInternalVariables::EMR);
        static constexpr auto EMI  = static_cast<size_t>(Wt1gInternalVariables::EMI);
        static constexpr auto Y_IR = static_cast<size_t>(Wt1gInternalVariables::IR);
        static constexpr auto Y_II = static_cast<size_t>(Wt1gInternalVariables::II);
        static constexpr auto PBR  = static_cast<size_t>(Wt1gInternalVariables::PBR);
        static constexpr auto QBR  = static_cast<size_t>(Wt1gInternalVariables::QBR);

        static constexpr auto OMEGA = static_cast<size_t>(Wt1gExternalVariables::OMEGA);
        static constexpr auto VR    = static_cast<size_t>(Wt1gExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Wt1gExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Wt1gCouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Wt1gCouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = WT1G_MANIFEST;

        explicit Wt1g(const ModelDataT& data);
        ~Wt1g() override;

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
        RealT Ls_{static_cast<RealT>(3.9)};
        RealT Lp_{static_cast<RealT>(0.18)};
        RealT Ra_{ZERO<RealT>};
        RealT Tpo_{static_cast<RealT>(0.85)};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT SE2_{static_cast<RealT>(0.18)};
        RealT Lpp_{static_cast<RealT>(0.18)};
        RealT Ll_{static_cast<RealT>(0.1)};
        RealT Tppo_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Lm_{ZERO<RealT>};
        RealT b1_{ZERO<RealT>};
        RealT b2_{ZERO<RealT>};
        RealT a1_{ZERO<RealT>};
        RealT a2_{ZERO<RealT>};
        RealT G_{ZERO<RealT>};
        RealT B_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

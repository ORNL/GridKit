/**
 * @file Cimtr3.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the CIMTR3 induction generator model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CIMTR3/Cimtr3Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      /// Internal variables of a `Cimtr3`.
      enum class Cimtr3InternalVariables : size_t
      {
        EPR,   ///< \f$E'_r\f$ Transient voltage, real component
        EPI,   ///< \f$E'_i\f$ Transient voltage, imaginary component
        EKR,   ///< \f$E_{\mathrm{k},r}\f$ Second cage voltage, real component
        EKI,   ///< \f$E_{\mathrm{k},i}\f$ Second cage voltage, imaginary component
        OMEGA, ///< \f$\omega\f$ Speed deviation
        IR,    ///< \f$I_r\f$ Terminal current, real component (system base)
        II,    ///< \f$I_i\f$ Terminal current, imaginary component (system base)
        PBR,   ///< \f$P^\mathrm{br}\f$ Active power into the bus (system base)
        QBR,   ///< \f$Q^\mathrm{br}\f$ Reactive power into the bus (system base)
      };

      /// External variables of a `Cimtr3`.
      enum class Cimtr3ExternalVariables : size_t
      {
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on system base
        VR,
        VI,
      };

      enum class Cimtr3CouplingTerms : size_t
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
      class Cimtr3 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Cimtr3Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Cimtr3, Cimtr3Data>;

        static constexpr auto EPR   = static_cast<size_t>(Cimtr3InternalVariables::EPR);
        static constexpr auto EPI   = static_cast<size_t>(Cimtr3InternalVariables::EPI);
        static constexpr auto EKR   = static_cast<size_t>(Cimtr3InternalVariables::EKR);
        static constexpr auto EKI   = static_cast<size_t>(Cimtr3InternalVariables::EKI);
        static constexpr auto OMEGA = static_cast<size_t>(Cimtr3InternalVariables::OMEGA);
        static constexpr auto Y_IR  = static_cast<size_t>(Cimtr3InternalVariables::IR);
        static constexpr auto Y_II  = static_cast<size_t>(Cimtr3InternalVariables::II);
        static constexpr auto PBR   = static_cast<size_t>(Cimtr3InternalVariables::PBR);
        static constexpr auto QBR   = static_cast<size_t>(Cimtr3InternalVariables::QBR);

        static constexpr auto PMECH = static_cast<size_t>(Cimtr3ExternalVariables::PMECH);
        static constexpr auto VR    = static_cast<size_t>(Cimtr3ExternalVariables::VR);
        static constexpr auto VI    = static_cast<size_t>(Cimtr3ExternalVariables::VI);

        static constexpr auto H_IR = static_cast<size_t>(Cimtr3CouplingTerms::IR);
        static constexpr auto H_II = static_cast<size_t>(Cimtr3CouplingTerms::II);

        bool in_service_{true};

      public:
        static constexpr const auto& manifest = CIMTR3_MANIFEST;

        explicit Cimtr3(const ModelDataT& data);
        ~Cimtr3() override;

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
        RealT speed_{ZERO<RealT>};
        RealT pbranch_{ZERO<RealT>};
        RealT qbranch_{ZERO<RealT>};
        RealT bsh_{ZERO<RealT>};
        RealT pmech_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tp_{static_cast<RealT>(0.85)};
        RealT Tpp_{ZERO<RealT>};
        RealT H_{static_cast<RealT>(3.5)};
        RealT X_{static_cast<RealT>(3.9)};
        RealT Xp_{static_cast<RealT>(0.18)};
        RealT Xpp_{ZERO<RealT>};
        RealT Xl_{static_cast<RealT>(0.1)};
        RealT E1_{ONE<RealT>};
        RealT SE1_{static_cast<RealT>(0.03)};
        RealT E2_{static_cast<RealT>(1.2)};
        RealT SE2_{static_cast<RealT>(0.18)};
        IdxT  Switch_{0};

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

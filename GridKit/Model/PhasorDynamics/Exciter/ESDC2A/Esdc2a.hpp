/**
 * @file Esdc2a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESDC2A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC2A/Esdc2aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esdc2a`.
      enum class Esdc2aInternalVariables : size_t
      {
        VE,  ///< \f$E_\mathrm{fd}'\f$ Exciter voltage before the speed multiplier
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XA,  ///< \f$x_A\f$ Regulator state
        VF,  ///< \f$V_F\f$ Rate feedback signal
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        VLL, ///< \f$V_\mathrm{LL}\f$ Lead-lag output
        VHV, ///< \f$V_\mathrm{HV}\f$ High-value gate output
        VR,  ///< \f$VREAL\f$ Limited regulator output
        SE,  ///< \f$s_e\f$ Saturation contribution
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter feedback signal
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esdc2a`.
      enum class Esdc2aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esdc2aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE DC2A DC-commutator excitation-system model with a bus-fed regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esdc2a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esdc2aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esdc2a, Esdc2aData>;

        static constexpr auto VE  = static_cast<size_t>(Esdc2aInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(Esdc2aInternalVariables::VC);
        static constexpr auto XA  = static_cast<size_t>(Esdc2aInternalVariables::XA);
        static constexpr auto VF  = static_cast<size_t>(Esdc2aInternalVariables::VF);
        static constexpr auto XLL = static_cast<size_t>(Esdc2aInternalVariables::XLL);
        static constexpr auto VLL = static_cast<size_t>(Esdc2aInternalVariables::VLL);
        static constexpr auto VHV = static_cast<size_t>(Esdc2aInternalVariables::VHV);
        static constexpr auto VR  = static_cast<size_t>(Esdc2aInternalVariables::VR);
        static constexpr auto SE  = static_cast<size_t>(Esdc2aInternalVariables::SE);
        static constexpr auto VFE = static_cast<size_t>(Esdc2aInternalVariables::VFE);
        static constexpr auto EFD = static_cast<size_t>(Esdc2aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esdc2aExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esdc2aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esdc2aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esdc2aExternalVariables::VUEL);
        static constexpr auto VREAL = static_cast<size_t>(Esdc2aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esdc2aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESDC2A_MANIFEST;

        explicit Esdc2a(const ModelDataT& data);
        ~Esdc2a() override;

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
        RealT speed_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(40.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT Ke_{static_cast<RealT>(0.1)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf1_{static_cast<RealT>(0.7)};
        bool  Spdmlt_{false};
        RealT E1_{static_cast<RealT>(2.8)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(3.7)};
        RealT SE2_{static_cast<RealT>(0.33)};
        IdxT  UEL_{0};
        bool  exclim_{true};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT uel_sum_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT lim_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

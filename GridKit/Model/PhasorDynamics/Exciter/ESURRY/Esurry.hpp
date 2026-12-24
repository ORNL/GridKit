/**
 * @file Esurry.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESURRY exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/EsurryData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esurry`.
      enum class EsurryInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VT1,   ///< \f$V_{T1}\f$ Filtered field-current feedback
        XF,    ///< \f$x_F\f$ Rate feedback state
        X2,    ///< \f$x_2\f$ Second lead-lag state
        X1,    ///< \f$x_1\f$ First lead-lag state
        EV,    ///< \f$e_V\f$ Voltage error
        VR,    ///< \f$VREAL\f$ Voltage-regulator output
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esurry`.
      enum class EsurryExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        IREF,  ///< \f$I_\mathrm{ref}\f$ Field-current reference
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class EsurryCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type AC1A alternator-rectifier excitation-system model, PSS/E form.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esurry : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename EsurryData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esurry, EsurryData>;

        static constexpr auto VE    = static_cast<size_t>(EsurryInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(EsurryInternalVariables::VC);
        static constexpr auto VT1   = static_cast<size_t>(EsurryInternalVariables::VT1);
        static constexpr auto XF    = static_cast<size_t>(EsurryInternalVariables::XF);
        static constexpr auto X2    = static_cast<size_t>(EsurryInternalVariables::X2);
        static constexpr auto X1    = static_cast<size_t>(EsurryInternalVariables::X1);
        static constexpr auto EV    = static_cast<size_t>(EsurryInternalVariables::EV);
        static constexpr auto VR    = static_cast<size_t>(EsurryInternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(EsurryInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(EsurryInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(EsurryInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(EsurryExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(EsurryExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(EsurryExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(EsurryExternalVariables::VS);
        static constexpr auto IREF  = static_cast<size_t>(EsurryExternalVariables::IREF);
        static constexpr auto VUEL  = static_cast<size_t>(EsurryExternalVariables::VUEL);
        static constexpr auto VREAL = static_cast<size_t>(EsurryExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(EsurryExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESURRY_MANIFEST;

        explicit Esurry(const ModelDataT& data);
        ~Esurry() override;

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
        RealT ve_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT iref_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Ta_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(5.0)};
        RealT Tc_{ZERO<RealT>};
        RealT Td_{static_cast<RealT>(0.02)};
        RealT K10_{static_cast<RealT>(400.0)};
        RealT T1_{static_cast<RealT>(0.02)};
        RealT K16_{ONE<RealT>};
        RealT Kf_{ONE<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Vrmax_{static_cast<RealT>(15.0)};
        RealT Vrmin_{static_cast<RealT>(-12.0)};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.38)};
        RealT Ke_{ONE<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

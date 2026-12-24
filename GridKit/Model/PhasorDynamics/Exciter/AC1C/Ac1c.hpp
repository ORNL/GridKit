/**
 * @file Ac1c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC1C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC1C/Ac1cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac1c`.
      enum class Ac1cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VA,    ///< \f$V_A\f$ Voltage-regulator output
        XLL,   ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,    ///< \f$x_F\f$ Rate feedback state
        EV,    ///< \f$e_V\f$ Voltage error
        VHV,   ///< \f$V_\mathrm{HV}\f$ High-value gate output
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac1c`.
      enum class Ac1cExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ Machine speed deviation
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,    ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,      ///< \f$V_S\f$ Stabilizer input signal
        VUEL,    ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,    ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VSCL,    ///< \f$V_\mathrm{scl}\f$ Stator-current limiter summation input
        VSCLUEL, ///< \f$V_\mathrm{sclu}\f$ Stator-current limiter under-excitation gate input
        VSCLOEL, ///< \f$V_\mathrm{sclo}\f$ Stator-current limiter over-excitation gate input
        VR,
        VI,
      };

      enum class Ac1cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC1C alternator-rectifier excitation-system model with selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac1c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac1cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac1c, Ac1cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac1cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac1cInternalVariables::VC);
        static constexpr auto VA    = static_cast<size_t>(Ac1cInternalVariables::VA);
        static constexpr auto XLL   = static_cast<size_t>(Ac1cInternalVariables::XLL);
        static constexpr auto XF    = static_cast<size_t>(Ac1cInternalVariables::XF);
        static constexpr auto EV    = static_cast<size_t>(Ac1cInternalVariables::EV);
        static constexpr auto VHV   = static_cast<size_t>(Ac1cInternalVariables::VHV);
        static constexpr auto EFE   = static_cast<size_t>(Ac1cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac1cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac1cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac1cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Ac1cExternalVariables::OMEGA);
        static constexpr auto IFD     = static_cast<size_t>(Ac1cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(Ac1cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac1cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac1cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac1cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac1cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac1cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac1cExternalVariables::VSCLOEL);
        static constexpr auto VR      = static_cast<size_t>(Ac1cExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(Ac1cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = AC1C_MANIFEST;

        explicit Ac1c(const ModelDataT& data);
        ~Ac1c() override;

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
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT vscl_{ZERO<RealT>};
        RealT vscluel_{ZERO<RealT>};
        RealT vscloel_{ZERO<RealT>};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(400.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT VaMax_{static_cast<RealT>(14.5)};
        RealT VaMin_{static_cast<RealT>(-14.5)};
        RealT Eefmax_{static_cast<RealT>(6.03)};
        RealT Eefmin_{static_cast<RealT>(-5.43)};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Vfemax_{static_cast<RealT>(8.0)};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.38)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT Vemin_{ZERO<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscluel_on_{ZERO<RealT>};
        RealT vscloel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

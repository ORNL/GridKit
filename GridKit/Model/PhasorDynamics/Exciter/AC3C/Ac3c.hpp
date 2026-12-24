/**
 * @file Ac3c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC3C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC3C/Ac3cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac3c`.
      enum class Ac3cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VA,    ///< \f$V_A\f$ Voltage-regulator output
        XLL,   ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,    ///< \f$x_F\f$ Rate feedback state
        XR,    ///< \f$x_R\f$ PID regulator integral state
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        VPID,  ///< \f$V_\mathrm{PID}\f$ PID regulator output
        VHV,   ///< \f$V_\mathrm{HV}\f$ High-value gate output
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac3c`.
      enum class Ac3cExternalVariables : size_t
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

      enum class Ac3cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC3C self-excited alternator-rectifier excitation-system model with a PID regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac3c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac3cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac3c, Ac3cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac3cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac3cInternalVariables::VC);
        static constexpr auto VA    = static_cast<size_t>(Ac3cInternalVariables::VA);
        static constexpr auto XLL   = static_cast<size_t>(Ac3cInternalVariables::XLL);
        static constexpr auto XF    = static_cast<size_t>(Ac3cInternalVariables::XF);
        static constexpr auto XR    = static_cast<size_t>(Ac3cInternalVariables::XR);
        static constexpr auto XD    = static_cast<size_t>(Ac3cInternalVariables::XD);
        static constexpr auto VPID  = static_cast<size_t>(Ac3cInternalVariables::VPID);
        static constexpr auto VHV   = static_cast<size_t>(Ac3cInternalVariables::VHV);
        static constexpr auto EFE   = static_cast<size_t>(Ac3cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac3cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac3cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac3cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Ac3cExternalVariables::OMEGA);
        static constexpr auto IFD     = static_cast<size_t>(Ac3cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(Ac3cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac3cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac3cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac3cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac3cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac3cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac3cExternalVariables::VSCLOEL);
        static constexpr auto VR      = static_cast<size_t>(Ac3cExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(Ac3cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = AC3C_MANIFEST;

        explicit Ac3c(const ModelDataT& data);
        ~Ac3c() override;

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
        RealT Tb_{ONE<RealT>};
        RealT Tc_{ONE<RealT>};
        RealT Ka_{static_cast<RealT>(45.62)};
        RealT Ta_{static_cast<RealT>(0.013)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Te_{static_cast<RealT>(1.17)};
        RealT Vemin_{static_cast<RealT>(0.1)};
        RealT Kr_{static_cast<RealT>(3.77)};
        RealT Kf_{static_cast<RealT>(0.143)};
        RealT Tf_{ONE<RealT>};
        RealT Kn_{static_cast<RealT>(0.05)};
        RealT Efdn_{static_cast<RealT>(2.36)};
        RealT Kc_{static_cast<RealT>(0.104)};
        RealT Kd_{static_cast<RealT>(0.499)};
        RealT Ke_{ONE<RealT>};
        RealT Vfemax_{static_cast<RealT>(16.0)};
        RealT E1_{static_cast<RealT>(6.24)};
        RealT SE1_{static_cast<RealT>(1.143)};
        RealT E2_{static_cast<RealT>(4.68)};
        RealT SE2_{static_cast<RealT>(0.1)};
        RealT Kpr_{ONE<RealT>};
        RealT Kir_{ZERO<RealT>};
        RealT Kdr_{ZERO<RealT>};
        RealT Tdr_{static_cast<RealT>(0.1)};
        RealT Vpidmax_{ONE<RealT>};
        RealT Vpidmin_{static_cast<RealT>(-1.0)};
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

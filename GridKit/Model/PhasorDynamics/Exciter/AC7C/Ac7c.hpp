/**
 * @file Ac7c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC7C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC7C/Ac7cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac7c`.
      enum class Ac7cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XR,    ///< \f$x_R\f$ PID regulator integral state
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        XF,    ///< \f$x_F\f$ Rate feedback state
        XA,    ///< \f$x_A\f$ Amplifier integral state
        VHC,   ///< \f$V_\mathrm{HC}\f$ Limited voltage reference
        UPID,  ///< \f$u_\mathrm{PID}\f$ Unlimited PID regulator output
        VPID,  ///< \f$V_\mathrm{PID}\f$ Voltage-regulator output
        VHV2,  ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VA,    ///< \f$V_A\f$ Amplifier output
        VB,    ///< \f$V_B\f$ Rectified source voltage
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac7c`.
      enum class Ac7cExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ Machine speed deviation
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
        IR,      ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,      ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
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

      enum class Ac7cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC7C alternator-rectifier excitation-system model with PID and PI regulators and selectable limiter and stabilizer inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac7c : public Component<scalar_type, index_type>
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
        using Component<scalar_type, index_type>::va_component_base_;

      private:
        using ScalarT      = scalar_type;
        using IdxT         = index_type;
        using RealT        = typename Component<ScalarT, IdxT>::RealT;
        using ModelDataT   = typename Ac7cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac7c, Ac7cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac7cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac7cInternalVariables::VC);
        static constexpr auto XR    = static_cast<size_t>(Ac7cInternalVariables::XR);
        static constexpr auto XD    = static_cast<size_t>(Ac7cInternalVariables::XD);
        static constexpr auto XF    = static_cast<size_t>(Ac7cInternalVariables::XF);
        static constexpr auto XA    = static_cast<size_t>(Ac7cInternalVariables::XA);
        static constexpr auto VHC   = static_cast<size_t>(Ac7cInternalVariables::VHC);
        static constexpr auto UPID  = static_cast<size_t>(Ac7cInternalVariables::UPID);
        static constexpr auto VPID  = static_cast<size_t>(Ac7cInternalVariables::VPID);
        static constexpr auto VHV2  = static_cast<size_t>(Ac7cInternalVariables::VHV2);
        static constexpr auto VA    = static_cast<size_t>(Ac7cInternalVariables::VA);
        static constexpr auto VB    = static_cast<size_t>(Ac7cInternalVariables::VB);
        static constexpr auto EFE   = static_cast<size_t>(Ac7cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac7cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac7cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac7cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Ac7cExternalVariables::OMEGA);
        static constexpr auto IFD     = static_cast<size_t>(Ac7cExternalVariables::IFD);
        static constexpr auto IR      = static_cast<size_t>(Ac7cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(Ac7cExternalVariables::II);
        static constexpr auto VREF    = static_cast<size_t>(Ac7cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac7cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac7cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac7cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac7cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac7cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac7cExternalVariables::VSCLOEL);
        static constexpr auto VR      = static_cast<size_t>(Ac7cExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(Ac7cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = AC7C_MANIFEST;

        explicit Ac7c(const ModelDataT& data);
        ~Ac7c() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT vscl_{ZERO<RealT>};
        RealT vscluel_{ZERO<RealT>};
        RealT vscloel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        IdxT  VOS_{1};
        IdxT  SW1_{1};
        IdxT  SW2_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(4.24)};
        RealT Kir_{static_cast<RealT>(4.24)};
        RealT Kdr_{ZERO<RealT>};
        RealT Tdr_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(5.79)};
        RealT Vrmin_{static_cast<RealT>(-5.79)};
        RealT Kpa_{static_cast<RealT>(65.36)};
        RealT Kia_{static_cast<RealT>(59.69)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Kp_{static_cast<RealT>(4.96)};
        RealT Kl_{static_cast<RealT>(10.0)};
        RealT KF1_{static_cast<RealT>(0.212)};
        RealT KF2_{ZERO<RealT>};
        RealT KF3_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT KC_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.1)};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT Vemin_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
        RealT Ki_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT Vbmax_{static_cast<RealT>(12.0)};
        RealT Kr_{ZERO<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT oel4_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
        RealT vos1_{ZERO<RealT>};
        RealT vos2_{ZERO<RealT>};
        RealT src_on_{ZERO<RealT>};
        RealT gvr_{ZERO<RealT>};
        RealT gvi_{ZERO<RealT>};
        RealT gir_{ZERO<RealT>};
        RealT gii_{ZERO<RealT>};
        RealT gdc_{ZERO<RealT>};
        RealT sup_on_{ZERO<RealT>};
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

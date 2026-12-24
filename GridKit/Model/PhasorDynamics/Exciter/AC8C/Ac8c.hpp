/**
 * @file Ac8c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC8C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC8C/Ac8cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac8c`.
      enum class Ac8cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        XR,    ///< \f$x_R\f$ PID regulator integral state
        VR,    ///< \f$VREAL\f$ Amplifier output
        VHC,   ///< \f$V_\mathrm{HC}\f$ Limited voltage reference
        UPID,  ///< \f$u_\mathrm{PID}\f$ Unlimited PID regulator output
        VPID,  ///< \f$V_\mathrm{PID}\f$ PID regulator output
        VHV2,  ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VB,    ///< \f$V_B\f$ Rectified source voltage
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac8c`.
      enum class Ac8cExternalVariables : size_t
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
        VREAL,
        VIMAG,
      };

      enum class Ac8cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC8C alternator-rectifier excitation-system model with a PID voltage regulator and selectable limiter and stabilizer inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac8c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac8cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac8c, Ac8cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac8cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac8cInternalVariables::VC);
        static constexpr auto XD    = static_cast<size_t>(Ac8cInternalVariables::XD);
        static constexpr auto XR    = static_cast<size_t>(Ac8cInternalVariables::XR);
        static constexpr auto VR    = static_cast<size_t>(Ac8cInternalVariables::VR);
        static constexpr auto VHC   = static_cast<size_t>(Ac8cInternalVariables::VHC);
        static constexpr auto UPID  = static_cast<size_t>(Ac8cInternalVariables::UPID);
        static constexpr auto VPID  = static_cast<size_t>(Ac8cInternalVariables::VPID);
        static constexpr auto VHV2  = static_cast<size_t>(Ac8cInternalVariables::VHV2);
        static constexpr auto VB    = static_cast<size_t>(Ac8cInternalVariables::VB);
        static constexpr auto EFE   = static_cast<size_t>(Ac8cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac8cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac8cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac8cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Ac8cExternalVariables::OMEGA);
        static constexpr auto IFD     = static_cast<size_t>(Ac8cExternalVariables::IFD);
        static constexpr auto IR      = static_cast<size_t>(Ac8cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(Ac8cExternalVariables::II);
        static constexpr auto VREF    = static_cast<size_t>(Ac8cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac8cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac8cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac8cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac8cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac8cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac8cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Ac8cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Ac8cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = AC8C_MANIFEST;

        explicit Ac8c(const ModelDataT& data);
        ~Ac8c() override;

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
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(80.0)};
        RealT Kir_{static_cast<RealT>(5.0)};
        RealT Kdr_{static_cast<RealT>(10.0)};
        RealT Tdr_{static_cast<RealT>(0.1)};
        RealT Vpidmax_{static_cast<RealT>(35.0)};
        RealT Vpidmin_{static_cast<RealT>(-35.0)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(35.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT KC_{static_cast<RealT>(0.55)};
        RealT Kd_{static_cast<RealT>(1.1)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Vfemax_{static_cast<RealT>(10.0)};
        RealT Vemin_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(6.5)};
        RealT SE1_{static_cast<RealT>(0.3)};
        RealT E2_{static_cast<RealT>(9.0)};
        RealT SE2_{static_cast<RealT>(3.0)};
        RealT Kp_{ONE<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT Vbmax_{static_cast<RealT>(1.5)};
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

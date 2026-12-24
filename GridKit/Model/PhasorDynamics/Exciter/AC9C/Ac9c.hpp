/**
 * @file Ac9c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC9C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC9C/Ac9cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac9c`.
      enum class Ac9cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XD,    ///< \f$x_D\f$ PID regulator derivative state
        XR,    ///< \f$x_R\f$ PID regulator integral state
        VR,    ///< \f$V_\mathrm{RA}\f$ Amplifier output
        XA,    ///< \f$x_A\f$ Field-current regulator integral state
        VF,    ///< \f$V_F\f$ Exciter field-current feedback signal
        VPID,  ///< \f$V_\mathrm{PID}\f$ Field-current reference
        VAVR,  ///< \f$V_\mathrm{AVR}\f$ Field-current regulator output
        VB1,   ///< \f$V_\mathrm{B1}\f$ Rectified voltage of the first source
        VB2,   ///< \f$V_\mathrm{B2}\f$ Rectified voltage of the second source
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac9c`.
      enum class Ac9cExternalVariables : size_t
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

      enum class Ac9cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC9C alternator-rectifier excitation-system model with PID and PI regulators, two power sources, and a selectable power stage.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac9c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac9cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac9c, Ac9cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac9cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac9cInternalVariables::VC);
        static constexpr auto XD    = static_cast<size_t>(Ac9cInternalVariables::XD);
        static constexpr auto XR    = static_cast<size_t>(Ac9cInternalVariables::XR);
        static constexpr auto VR    = static_cast<size_t>(Ac9cInternalVariables::VR);
        static constexpr auto XA    = static_cast<size_t>(Ac9cInternalVariables::XA);
        static constexpr auto VF    = static_cast<size_t>(Ac9cInternalVariables::VF);
        static constexpr auto VPID  = static_cast<size_t>(Ac9cInternalVariables::VPID);
        static constexpr auto VAVR  = static_cast<size_t>(Ac9cInternalVariables::VAVR);
        static constexpr auto VB1   = static_cast<size_t>(Ac9cInternalVariables::VB1);
        static constexpr auto VB2   = static_cast<size_t>(Ac9cInternalVariables::VB2);
        static constexpr auto EFE   = static_cast<size_t>(Ac9cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac9cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac9cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac9cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Ac9cExternalVariables::OMEGA);
        static constexpr auto IFD     = static_cast<size_t>(Ac9cExternalVariables::IFD);
        static constexpr auto IR      = static_cast<size_t>(Ac9cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(Ac9cExternalVariables::II);
        static constexpr auto VREF    = static_cast<size_t>(Ac9cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac9cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac9cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac9cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac9cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac9cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac9cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Ac9cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Ac9cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = AC9C_MANIFEST;

        explicit Ac9c(const ModelDataT& data);
        ~Ac9c() override;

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
        IdxT  SW1_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(10.0)};
        RealT Kir_{static_cast<RealT>(10.0)};
        RealT Kdr_{ZERO<RealT>};
        RealT Tdr_{ZERO<RealT>};
        RealT Vpidmax_{static_cast<RealT>(2.0)};
        RealT Vpidmin_{ZERO<RealT>};
        RealT KPA_{static_cast<RealT>(4.0)};
        RealT KIA_{static_cast<RealT>(10.0)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-1.0)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT KF_{static_cast<RealT>(0.2)};
        RealT Tf_{static_cast<RealT>(0.01)};
        RealT KFW_{ONE<RealT>};
        RealT VFWmax_{static_cast<RealT>(10.0)};
        RealT VFWmin_{ZERO<RealT>};
        IdxT  SCT_{1};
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
        RealT KP_{static_cast<RealT>(5.0)};
        RealT KI1_{ZERO<RealT>};
        RealT KI2_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT KC2_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT VbMax1_{static_cast<RealT>(12.0)};
        RealT VbMax2_{static_cast<RealT>(5.0)};
        RealT Vlim1_{ZERO<RealT>};
        RealT Vlim2_{static_cast<RealT>(-0.1)};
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
        RealT src_on_{ZERO<RealT>};
        RealT gvr_{ZERO<RealT>};
        RealT gvi_{ZERO<RealT>};
        RealT gir_{ZERO<RealT>};
        RealT gii_{ZERO<RealT>};
        RealT gdc_{ZERO<RealT>};
        RealT sct_on_{ZERO<RealT>};
        RealT vi_min_{ZERO<RealT>};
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

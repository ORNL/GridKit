/**
 * @file Ac11c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC11C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC11C/Ac11cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac11c`.
      enum class Ac11cInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XB,    ///< \f$x_B\f$ Regulator lead state
        XN,    ///< \f$x_N\f$ Regulator integral state
        XBP,   ///< \f$x_{BP}\f$ Stabilizer lead state
        XP,    ///< \f$x_P\f$ Stabilizer integral state
        XU,    ///< \f$x_U\f$ Under-excitation integral state
        XO,    ///< \f$x_O\f$ Over-excitation integral state
        LIM,   ///< \f$s_L\f$ Limiter activity
        BST,   ///< \f$s_B\f$ Boost source activity
        VHC,   ///< \f$V_\mathrm{HC}\f$ Limited voltage reference
        UN,    ///< \f$u_N\f$ Unlimited regulator output
        UU,    ///< \f$u_U\f$ Unlimited under-excitation regulator output
        UO,    ///< \f$u_O\f$ Unlimited over-excitation regulator output
        VR,    ///< \f$VREAL\f$ Regulator output
        VHV2,  ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VA,    ///< \f$V_A\f$ Controller output
        VB1,   ///< \f$V_\mathrm{B1}\f$ Rectified voltage of the first source
        VB2,   ///< \f$V_\mathrm{B2}\f$ Rectified voltage of the second source
        EFE,   ///< \f$E_\mathrm{FE}\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac11c`.
      enum class Ac11cExternalVariables : size_t
      {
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

      enum class Ac11cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC11C alternator-rectifier excitation-system model with limiter-dependent PI regulators and a boost source.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac11c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac11cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac11c, Ac11cData>;

        static constexpr auto VE    = static_cast<size_t>(Ac11cInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Ac11cInternalVariables::VC);
        static constexpr auto XB    = static_cast<size_t>(Ac11cInternalVariables::XB);
        static constexpr auto XN    = static_cast<size_t>(Ac11cInternalVariables::XN);
        static constexpr auto XBP   = static_cast<size_t>(Ac11cInternalVariables::XBP);
        static constexpr auto XP    = static_cast<size_t>(Ac11cInternalVariables::XP);
        static constexpr auto XU    = static_cast<size_t>(Ac11cInternalVariables::XU);
        static constexpr auto XO    = static_cast<size_t>(Ac11cInternalVariables::XO);
        static constexpr auto LIM   = static_cast<size_t>(Ac11cInternalVariables::LIM);
        static constexpr auto BST   = static_cast<size_t>(Ac11cInternalVariables::BST);
        static constexpr auto VHC   = static_cast<size_t>(Ac11cInternalVariables::VHC);
        static constexpr auto UN    = static_cast<size_t>(Ac11cInternalVariables::UN);
        static constexpr auto UU    = static_cast<size_t>(Ac11cInternalVariables::UU);
        static constexpr auto UO    = static_cast<size_t>(Ac11cInternalVariables::UO);
        static constexpr auto VR    = static_cast<size_t>(Ac11cInternalVariables::VR);
        static constexpr auto VHV2  = static_cast<size_t>(Ac11cInternalVariables::VHV2);
        static constexpr auto VA    = static_cast<size_t>(Ac11cInternalVariables::VA);
        static constexpr auto VB1   = static_cast<size_t>(Ac11cInternalVariables::VB1);
        static constexpr auto VB2   = static_cast<size_t>(Ac11cInternalVariables::VB2);
        static constexpr auto EFE   = static_cast<size_t>(Ac11cInternalVariables::EFE);
        static constexpr auto VFE   = static_cast<size_t>(Ac11cInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Ac11cInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Ac11cInternalVariables::EFD);

        static constexpr auto IFD     = static_cast<size_t>(Ac11cExternalVariables::IFD);
        static constexpr auto IR      = static_cast<size_t>(Ac11cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(Ac11cExternalVariables::II);
        static constexpr auto VREF    = static_cast<size_t>(Ac11cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac11cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac11cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac11cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac11cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac11cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac11cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Ac11cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Ac11cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = AC11C_MANIFEST;

        explicit Ac11c(const ModelDataT& data);
        ~Ac11c() override;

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
        IdxT  VOS_{1};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        IdxT  SW1_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Kpa_{static_cast<RealT>(20.0)};
        RealT Tia_{static_cast<RealT>(4.0)};
        RealT KPU_{static_cast<RealT>(10.0)};
        RealT TIU_{static_cast<RealT>(4.0)};
        RealT Kb_{static_cast<RealT>(5.0)};
        RealT Tb_{ONE<RealT>};
        RealT KPO_{static_cast<RealT>(10.0)};
        RealT TIO_{static_cast<RealT>(4.0)};
        RealT VRSmax_{static_cast<RealT>(2.0)};
        RealT VRSmin_{static_cast<RealT>(-2.0)};
        RealT VRmax_{static_cast<RealT>(10.0)};
        RealT VRmin_{static_cast<RealT>(-10.0)};
        RealT VaMax_{static_cast<RealT>(10.0)};
        RealT VaMin_{static_cast<RealT>(-10.0)};
        RealT Te_{static_cast<RealT>(1.1)};
        RealT KC_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT Ke_{ONE<RealT>};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT Vemin_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
        RealT KP_{ONE<RealT>};
        RealT KI_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT VbMax1_{static_cast<RealT>(1.5)};
        RealT KI2_{ZERO<RealT>};
        RealT KC2_{ZERO<RealT>};
        RealT VbMax2_{static_cast<RealT>(5.0)};
        RealT KBOOST_{ZERO<RealT>};
        RealT VBOOST_{ZERO<RealT>};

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
        RealT vos3_{ZERO<RealT>};
        RealT src_on_{ZERO<RealT>};
        RealT gvr_{ZERO<RealT>};
        RealT gvi_{ZERO<RealT>};
        RealT gir_{ZERO<RealT>};
        RealT gii_{ZERO<RealT>};
        RealT gdc_{ZERO<RealT>};
        RealT boost_on_{ZERO<RealT>};
        RealT vi_min_{ZERO<RealT>};
        RealT t_lim_{ZERO<RealT>};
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

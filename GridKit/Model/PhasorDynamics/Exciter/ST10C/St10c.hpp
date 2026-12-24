/**
 * @file St10c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST10C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST10C/St10cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St10c`.
      enum class St10cInternalVariables : size_t
      {
        VAS,  ///< \f$V_\mathrm{AS}\f$ Rectifier control signal
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        X1,   ///< \f$x_{1}\f$ Regulator lead-lag state, stage 1
        X2,   ///< \f$x_{2}\f$ Regulator lead-lag state, stage 2
        XRS1, ///< \f$x_{\mathrm{RS}1}\f$ Stabilizer branch lead-lag state, stage 1
        XRS2, ///< \f$x_{\mathrm{RS}2}\f$ Stabilizer branch lead-lag state, stage 2
        XU1,  ///< \f$x_{U1}\f$ Under-excitation lead-lag state, stage 1
        XU2,  ///< \f$x_{U2}\f$ Under-excitation lead-lag state, stage 2
        XO1,  ///< \f$x_{O1}\f$ Over-excitation lead-lag state, stage 1
        XO2,  ///< \f$x_{O2}\f$ Over-excitation lead-lag state, stage 2
        XLIM, ///< \f$x_\mathrm{lim}\f$ Limiter-active indicator
        VHV2, ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VLV2, ///< \f$V_\mathrm{LV2}\f$ Low-value gate output
        VR,   ///< \f$VREAL\f$ Limited regulator output
        VHV3, ///< \f$V_\mathrm{HV3}\f$ High-value gate output
        VB,   ///< \f$V_B\f$ Rectified source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St10c`.
      enum class St10cExternalVariables : size_t
      {
        IR,      ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,      ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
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

      enum class St10cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST10C static excitation-system model with limiter-dependent lead-lag compensation, a separate stabilizer branch, and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St10c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St10cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St10c, St10cData>;

        static constexpr auto VAS  = static_cast<size_t>(St10cInternalVariables::VAS);
        static constexpr auto VC   = static_cast<size_t>(St10cInternalVariables::VC);
        static constexpr auto X1   = static_cast<size_t>(St10cInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(St10cInternalVariables::X2);
        static constexpr auto XRS1 = static_cast<size_t>(St10cInternalVariables::XRS1);
        static constexpr auto XRS2 = static_cast<size_t>(St10cInternalVariables::XRS2);
        static constexpr auto XU1  = static_cast<size_t>(St10cInternalVariables::XU1);
        static constexpr auto XU2  = static_cast<size_t>(St10cInternalVariables::XU2);
        static constexpr auto XO1  = static_cast<size_t>(St10cInternalVariables::XO1);
        static constexpr auto XO2  = static_cast<size_t>(St10cInternalVariables::XO2);
        static constexpr auto XLIM = static_cast<size_t>(St10cInternalVariables::XLIM);
        static constexpr auto VHV2 = static_cast<size_t>(St10cInternalVariables::VHV2);
        static constexpr auto VLV2 = static_cast<size_t>(St10cInternalVariables::VLV2);
        static constexpr auto VR   = static_cast<size_t>(St10cInternalVariables::VR);
        static constexpr auto VHV3 = static_cast<size_t>(St10cInternalVariables::VHV3);
        static constexpr auto VB   = static_cast<size_t>(St10cInternalVariables::VB);
        static constexpr auto EFD  = static_cast<size_t>(St10cInternalVariables::EFD);

        static constexpr auto IR      = static_cast<size_t>(St10cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St10cExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St10cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St10cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St10cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St10cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St10cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St10cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St10cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St10cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St10cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St10cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST10C_MANIFEST;

        explicit St10c(const ModelDataT& data);
        ~St10c() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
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
        RealT Tr_{static_cast<RealT>(0.01)};
        RealT Kr_{static_cast<RealT>(500.0)};
        RealT TC1_{static_cast<RealT>(1.5)};
        RealT TB1_{static_cast<RealT>(12.5)};
        RealT TC2_{static_cast<RealT>(0.1)};
        RealT TB2_{static_cast<RealT>(0.1)};
        RealT TUC1_{static_cast<RealT>(1.5)};
        RealT TUB1_{static_cast<RealT>(12.5)};
        RealT TUC2_{static_cast<RealT>(0.1)};
        RealT TUB2_{static_cast<RealT>(0.1)};
        RealT TOC1_{static_cast<RealT>(1.5)};
        RealT TOB1_{static_cast<RealT>(12.5)};
        RealT TOC2_{static_cast<RealT>(0.1)};
        RealT TOB2_{static_cast<RealT>(0.1)};
        RealT VRSmax_{static_cast<RealT>(5.0)};
        RealT VRSmin_{static_cast<RealT>(-5.0)};
        RealT VRmax_{static_cast<RealT>(10.0)};
        RealT VRmin_{static_cast<RealT>(-8.7)};
        RealT T1_{static_cast<RealT>(0.004)};
        RealT Kp_{ONE<RealT>};
        RealT KC_{static_cast<RealT>(0.01)};
        RealT KI_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT VbMax_{static_cast<RealT>(1.5)};

        /// Derived from the parameters and the initial operating point
        RealT vos1_{ZERO<RealT>};
        RealT vos2_{ZERO<RealT>};
        RealT vos3_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
        RealT v2_max_{ZERO<RealT>};
        RealT vrs2_max_{ZERO<RealT>};
        RealT vu2_max_{ZERO<RealT>};
        RealT vo2_max_{ZERO<RealT>};
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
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

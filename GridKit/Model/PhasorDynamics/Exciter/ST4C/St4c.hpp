/**
 * @file St4c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST4C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST4C/St4cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St4c`.
      enum class St4cInternalVariables : size_t
      {
        XM,   ///< \f$x_M\f$ Inner regulator integral state
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        VA,   ///< \f$V_A\f$ Rectifier control signal
        XR,   ///< \f$x_R\f$ Voltage-regulator integral state
        VG,   ///< \f$V_G\f$ Field-voltage feedback
        VX,   ///< \f$V_X\f$ First high-value gate output plus filtered terminal voltage
        VR,   ///< \f$VREAL\f$ Limited voltage-regulator output
        VM,   ///< \f$V_M\f$ Limited inner regulator output
        VHV3, ///< \f$V_\mathrm{HV3}\f$ High-value gate output
        VLV3, ///< \f$V_\mathrm{LV3}\f$ Low-value gate output
        VB,   ///< \f$V_B\f$ Rectified source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St4c`.
      enum class St4cExternalVariables : size_t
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

      enum class St4cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST4C static excitation-system model with outer and inner regulators and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St4c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St4cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St4c, St4cData>;

        static constexpr auto XM   = static_cast<size_t>(St4cInternalVariables::XM);
        static constexpr auto VC   = static_cast<size_t>(St4cInternalVariables::VC);
        static constexpr auto VA   = static_cast<size_t>(St4cInternalVariables::VA);
        static constexpr auto XR   = static_cast<size_t>(St4cInternalVariables::XR);
        static constexpr auto VG   = static_cast<size_t>(St4cInternalVariables::VG);
        static constexpr auto VX   = static_cast<size_t>(St4cInternalVariables::VX);
        static constexpr auto VR   = static_cast<size_t>(St4cInternalVariables::VR);
        static constexpr auto VM   = static_cast<size_t>(St4cInternalVariables::VM);
        static constexpr auto VHV3 = static_cast<size_t>(St4cInternalVariables::VHV3);
        static constexpr auto VLV3 = static_cast<size_t>(St4cInternalVariables::VLV3);
        static constexpr auto VB   = static_cast<size_t>(St4cInternalVariables::VB);
        static constexpr auto EFD  = static_cast<size_t>(St4cInternalVariables::EFD);

        static constexpr auto IR      = static_cast<size_t>(St4cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St4cExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St4cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St4cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St4cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St4cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St4cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St4cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St4cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St4cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St4cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St4cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST4C_MANIFEST;

        explicit St4c(const ModelDataT& data);
        ~St4c() override;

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
        RealT Tr_{ZERO<RealT>};
        RealT Kpr_{static_cast<RealT>(10.75)};
        RealT Kir_{static_cast<RealT>(10.75)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.87)};
        RealT Kpm_{ONE<RealT>};
        RealT Kim_{ZERO<RealT>};
        RealT VmMax_{static_cast<RealT>(99.0)};
        RealT VmMin_{static_cast<RealT>(-99.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT VaMax_{static_cast<RealT>(99.0)};
        RealT VaMin_{static_cast<RealT>(-99.0)};
        RealT Kg_{ZERO<RealT>};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT VgMax_{static_cast<RealT>(99.0)};
        RealT Kp_{static_cast<RealT>(9.3)};
        RealT Ki_{ZERO<RealT>};
        RealT Xl_{static_cast<RealT>(0.124)};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.113)};
        RealT VbMax_{static_cast<RealT>(11.63)};

        /// Derived from the parameters and the initial operating point
        RealT vos1_{ZERO<RealT>};
        RealT vos2_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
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

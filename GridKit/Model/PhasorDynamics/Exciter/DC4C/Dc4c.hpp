/**
 * @file Dc4c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DC4C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC4C/Dc4cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Dc4c`.
      enum class Dc4cInternalVariables : size_t
      {
        EX,   ///< \f$E_\mathrm{fd}'\f$ Exciter voltage before the speed multiplier
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XI,   ///< \f$x_I\f$ Regulator integral state
        XD,   ///< \f$x_D\f$ Regulator derivative state
        VR,   ///< \f$VREAL\f$ Amplifier output
        XF,   ///< \f$x_F\f$ Rate feedback state
        VPID, ///< \f$V_\mathrm{PID}\f$ Limited PID regulator output
        VHV,  ///< \f$V_\mathrm{HV}\f$ High-value gate output
        VLV,  ///< \f$V_\mathrm{LV}\f$ Low-value gate output
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter feedback signal
        VB,   ///< \f$V_B\f$ Rectified source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Dc4c`.
      enum class Dc4cExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ Machine speed deviation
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

      enum class Dc4cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE DC4C DC-commutator excitation-system model with a PID regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Dc4c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Dc4cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Dc4c, Dc4cData>;

        static constexpr auto EX   = static_cast<size_t>(Dc4cInternalVariables::EX);
        static constexpr auto VC   = static_cast<size_t>(Dc4cInternalVariables::VC);
        static constexpr auto XI   = static_cast<size_t>(Dc4cInternalVariables::XI);
        static constexpr auto XD   = static_cast<size_t>(Dc4cInternalVariables::XD);
        static constexpr auto VR   = static_cast<size_t>(Dc4cInternalVariables::VR);
        static constexpr auto XF   = static_cast<size_t>(Dc4cInternalVariables::XF);
        static constexpr auto VPID = static_cast<size_t>(Dc4cInternalVariables::VPID);
        static constexpr auto VHV  = static_cast<size_t>(Dc4cInternalVariables::VHV);
        static constexpr auto VLV  = static_cast<size_t>(Dc4cInternalVariables::VLV);
        static constexpr auto VFE  = static_cast<size_t>(Dc4cInternalVariables::VFE);
        static constexpr auto VB   = static_cast<size_t>(Dc4cInternalVariables::VB);
        static constexpr auto EFD  = static_cast<size_t>(Dc4cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Dc4cExternalVariables::OMEGA);
        static constexpr auto IR      = static_cast<size_t>(Dc4cExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(Dc4cExternalVariables::II);
        static constexpr auto VREF    = static_cast<size_t>(Dc4cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Dc4cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Dc4cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Dc4cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Dc4cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Dc4cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Dc4cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Dc4cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Dc4cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = DC4C_MANIFEST;

        explicit Dc4c(const ModelDataT& data);
        ~Dc4c() override;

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
        RealT Kpr_{static_cast<RealT>(80.0)};
        RealT Kir_{static_cast<RealT>(20.0)};
        RealT KDR_{static_cast<RealT>(20.0)};
        RealT TDR_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(2.7)};
        RealT Vrmin_{static_cast<RealT>(-0.9)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.2)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Vemin_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(1.75)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(2.33)};
        RealT SE2_{static_cast<RealT>(0.27)};
        RealT Kp_{ONE<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT XL_{ZERO<RealT>};
        RealT ThetaP_{ZERO<RealT>};
        RealT KC1_{ZERO<RealT>};
        RealT Vbmax_{static_cast<RealT>(1.25)};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT kp_re_{ZERO<RealT>};
        RealT kp_im_{ZERO<RealT>};
        RealT ki_re_{ZERO<RealT>};
        RealT ki_im_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};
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

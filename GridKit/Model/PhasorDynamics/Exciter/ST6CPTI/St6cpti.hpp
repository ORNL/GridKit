/**
 * @file St6cpti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST6CPTI exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST6CPTI/St6cptiData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St6cpti`.
      enum class St6cptiInternalVariables : size_t
      {
        VM,   ///< \f$V_M\f$ Rectifier control signal
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        VLR,  ///< \f$V_\mathrm{LR}\f$ Field-current limiter output
        XI,   ///< \f$x_I\f$ Voltage-regulator integral state
        VG,   ///< \f$V_G\f$ Field-voltage feedback
        XD,   ///< \f$x_D\f$ Voltage-regulator derivative state
        VX,   ///< \f$V_X\f$ First high-value gate output plus filtered terminal voltage
        VA,   ///< \f$V_A\f$ Limited voltage-regulator output
        VHV4, ///< \f$V_\mathrm{HV4}\f$ High-value gate output
        VR,   ///< \f$VREAL\f$ Second low-value gate output
        VB,   ///< \f$V_B\f$ Rectified source voltage
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St6cpti`.
      enum class St6cptiExternalVariables : size_t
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

      enum class St6cptiCouplingTerms : size_t
      {
      };

      /**
       * @brief PSS/E variant of the IEEE ST6C static excitation-system model with a proportional-integral-derivative voltage regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St6cpti : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St6cptiData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St6cpti, St6cptiData>;

        static constexpr auto VM   = static_cast<size_t>(St6cptiInternalVariables::VM);
        static constexpr auto VC   = static_cast<size_t>(St6cptiInternalVariables::VC);
        static constexpr auto VLR  = static_cast<size_t>(St6cptiInternalVariables::VLR);
        static constexpr auto XI   = static_cast<size_t>(St6cptiInternalVariables::XI);
        static constexpr auto VG   = static_cast<size_t>(St6cptiInternalVariables::VG);
        static constexpr auto XD   = static_cast<size_t>(St6cptiInternalVariables::XD);
        static constexpr auto VX   = static_cast<size_t>(St6cptiInternalVariables::VX);
        static constexpr auto VA   = static_cast<size_t>(St6cptiInternalVariables::VA);
        static constexpr auto VHV4 = static_cast<size_t>(St6cptiInternalVariables::VHV4);
        static constexpr auto VR   = static_cast<size_t>(St6cptiInternalVariables::VR);
        static constexpr auto VB   = static_cast<size_t>(St6cptiInternalVariables::VB);
        static constexpr auto EFD  = static_cast<size_t>(St6cptiInternalVariables::EFD);

        static constexpr auto IR      = static_cast<size_t>(St6cptiExternalVariables::IR);
        static constexpr auto II      = static_cast<size_t>(St6cptiExternalVariables::II);
        static constexpr auto IFD     = static_cast<size_t>(St6cptiExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St6cptiExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St6cptiExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St6cptiExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St6cptiExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St6cptiExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St6cptiExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St6cptiExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St6cptiExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St6cptiExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST6CPTI_MANIFEST;

        explicit St6cpti(const ModelDataT& data);
        ~St6cpti() override;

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
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        IdxT  SW1_{1};
        RealT Tr_{static_cast<RealT>(0.012)};
        RealT Kpa_{static_cast<RealT>(18.038)};
        RealT Kia_{static_cast<RealT>(45.094)};
        RealT Kda_{ZERO<RealT>};
        RealT Tda_{ZERO<RealT>};
        RealT VaMax_{static_cast<RealT>(4.81)};
        RealT VaMin_{static_cast<RealT>(-3.85)};
        RealT Kff_{ONE<RealT>};
        RealT Km_{ONE<RealT>};
        RealT Kcl_{static_cast<RealT>(1.0577)};
        RealT Klr_{static_cast<RealT>(17.33)};
        RealT Ilr_{static_cast<RealT>(4.164)};
        RealT Vrmax_{static_cast<RealT>(4.81)};
        RealT Vrmin_{static_cast<RealT>(-3.85)};
        RealT Kg_{ONE<RealT>};
        RealT Tg_{static_cast<RealT>(0.02)};
        RealT VmMax_{static_cast<RealT>(4.81)};
        RealT VmMin_{static_cast<RealT>(-3.85)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Kp_{ONE<RealT>};
        RealT Ki_{ZERO<RealT>};
        RealT Xl_{ZERO<RealT>};
        RealT ThetaPDeg_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.04)};
        RealT VbMax_{static_cast<RealT>(1.5)};

        /// Derived from the parameters and the initial operating point
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT oel4_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT uel4_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
        RealT scl4_{ZERO<RealT>};
        RealT lr_on_{ZERO<RealT>};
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

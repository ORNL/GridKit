/**
 * @file St7c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST7C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST7C/St7cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St7c`.
      enum class St7cInternalVariables : size_t
      {
        XE,   ///< \f$x_E\f$ Field-voltage state
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XG,   ///< \f$x_G\f$ Input lead-lag state
        XLL,  ///< \f$x_\mathrm{LL}\f$ Regulator lead-lag state
        XF,   ///< \f$x_F\f$ Field-voltage feedback state
        VHV2, ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VFB,  ///< \f$V_\mathrm{FB}\f$ Limited reference signal
        VPI,  ///< \f$V_\mathrm{PI}\f$ Regulator output
        VHV3, ///< \f$V_\mathrm{HV3}\f$ High-value gate output
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St7c`.
      enum class St7cExternalVariables : size_t
      {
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

      enum class St7cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST7C static excitation-system model with a proportional-integral regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St7c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St7cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St7c, St7cData>;

        static constexpr auto XE   = static_cast<size_t>(St7cInternalVariables::XE);
        static constexpr auto VC   = static_cast<size_t>(St7cInternalVariables::VC);
        static constexpr auto XG   = static_cast<size_t>(St7cInternalVariables::XG);
        static constexpr auto XLL  = static_cast<size_t>(St7cInternalVariables::XLL);
        static constexpr auto XF   = static_cast<size_t>(St7cInternalVariables::XF);
        static constexpr auto VHV2 = static_cast<size_t>(St7cInternalVariables::VHV2);
        static constexpr auto VFB  = static_cast<size_t>(St7cInternalVariables::VFB);
        static constexpr auto VPI  = static_cast<size_t>(St7cInternalVariables::VPI);
        static constexpr auto VHV3 = static_cast<size_t>(St7cInternalVariables::VHV3);
        static constexpr auto EFD  = static_cast<size_t>(St7cInternalVariables::EFD);

        static constexpr auto VREF    = static_cast<size_t>(St7cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St7cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St7cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St7cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St7cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St7cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St7cExternalVariables::VSCLOEL);
        static constexpr auto VR      = static_cast<size_t>(St7cExternalVariables::VR);
        static constexpr auto VI      = static_cast<size_t>(St7cExternalVariables::VI);

      public:
        static constexpr const auto& manifest = ST7C_MANIFEST;

        explicit St7c(const ModelDataT& data);
        ~St7c() override;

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
        RealT Tg_{ONE<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        RealT Kpa_{static_cast<RealT>(40.0)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{static_cast<RealT>(-4.5)};
        RealT Kh_{ONE<RealT>};
        RealT Kl_{ONE<RealT>};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{ONE<RealT>};
        RealT Kia_{ONE<RealT>};
        RealT Tia_{static_cast<RealT>(3.0)};
        RealT Ta_{static_cast<RealT>(0.01)};

        /// Derived from the parameters and the initial operating point
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT scl3_{ZERO<RealT>};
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

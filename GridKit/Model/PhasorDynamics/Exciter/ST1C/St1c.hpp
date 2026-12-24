/**
 * @file St1c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ST1C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `St1c`.
      enum class St1cInternalVariables : size_t
      {
        VA,   ///< \f$V_A\f$ Voltage-regulator output
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ First lead-lag state
        XLL1, ///< \f$x_\mathrm{LL1}\f$ Second lead-lag state
        XF,   ///< \f$x_F\f$ Rate feedback state
        VI,   ///< \f$VIMAG\f$ Limited voltage error
        VHV2, ///< \f$V_\mathrm{HV2}\f$ High-value gate output
        VLV2, ///< \f$V_\mathrm{LV2}\f$ Low-value gate output
        VHV3, ///< \f$V_\mathrm{HV3}\f$ High-value gate output
        VLV3, ///< \f$V_\mathrm{LV3}\f$ Low-value gate output
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `St1c`.
      enum class St1cExternalVariables : size_t
      {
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

      enum class St1cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST1C potential-source static excitation-system model with selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class St1c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename St1cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<St1c, St1cData>;

        static constexpr auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        static constexpr auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        static constexpr auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        static constexpr auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        static constexpr auto XF   = static_cast<size_t>(St1cInternalVariables::XF);
        static constexpr auto VI   = static_cast<size_t>(St1cInternalVariables::VI);
        static constexpr auto VHV2 = static_cast<size_t>(St1cInternalVariables::VHV2);
        static constexpr auto VLV2 = static_cast<size_t>(St1cInternalVariables::VLV2);
        static constexpr auto VHV3 = static_cast<size_t>(St1cInternalVariables::VHV3);
        static constexpr auto VLV3 = static_cast<size_t>(St1cInternalVariables::VLV3);
        static constexpr auto EFD  = static_cast<size_t>(St1cInternalVariables::EFD);

        static constexpr auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(St1cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(St1cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ST1C_MANIFEST;

        explicit St1c(const ModelDataT& data);
        ~St1c() override;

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
        IdxT  VOS_{1};
        RealT Tr_{static_cast<RealT>(0.01)};
        RealT ViMax_{static_cast<RealT>(99.0)};
        RealT ViMin_{static_cast<RealT>(-99.0)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{ONE<RealT>};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb1_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(210.0)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT VaMax_{static_cast<RealT>(99.0)};
        RealT VaMin_{static_cast<RealT>(-99.0)};
        RealT Vrmax_{static_cast<RealT>(6.43)};
        RealT Vrmin_{static_cast<RealT>(-6.0)};
        RealT Kc_{static_cast<RealT>(0.038)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Klr_{static_cast<RealT>(4.54)};
        RealT Ilr_{static_cast<RealT>(4.4)};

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
        RealT vos1_{ZERO<RealT>};
        RealT vos2_{ZERO<RealT>};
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

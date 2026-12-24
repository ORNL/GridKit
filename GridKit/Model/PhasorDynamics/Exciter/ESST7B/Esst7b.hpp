/**
 * @file Esst7b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESST7B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esst7b`.
      enum class Esst7bInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XG,  ///< \f$x_G\f$ Input lead-lag state
        XLL, ///< \f$x_\mathrm{LL}\f$ Regulator lead-lag state
        XF,  ///< \f$x_F\f$ Output feedback state
        VRF, ///< \f$V_\mathrm{RF}\f$ Limited reference signal
        VPI, ///< \f$V_\mathrm{PI}\f$ Regulator output
        VR,  ///< \f$VREAL\f$ Limited field-voltage command
      };

      /// External variables of a `Esst7b`.
      enum class Esst7bExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VSCL, ///< \f$V_\mathrm{scl}\f$ Stator-current limiter input
        VREAL,
        VIMAG,
      };

      enum class Esst7bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE ST7B static excitation-system model with a proportional-integral regulator and selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esst7b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esst7bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esst7b, Esst7bData>;

        static constexpr auto EFD = static_cast<size_t>(Esst7bInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(Esst7bInternalVariables::VC);
        static constexpr auto XG  = static_cast<size_t>(Esst7bInternalVariables::XG);
        static constexpr auto XLL = static_cast<size_t>(Esst7bInternalVariables::XLL);
        static constexpr auto XF  = static_cast<size_t>(Esst7bInternalVariables::XF);
        static constexpr auto VRF = static_cast<size_t>(Esst7bInternalVariables::VRF);
        static constexpr auto VPI = static_cast<size_t>(Esst7bInternalVariables::VPI);
        static constexpr auto VR  = static_cast<size_t>(Esst7bInternalVariables::VR);

        static constexpr auto VREF  = static_cast<size_t>(Esst7bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esst7bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esst7bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esst7bExternalVariables::VOEL);
        static constexpr auto VSCL  = static_cast<size_t>(Esst7bExternalVariables::VSCL);
        static constexpr auto VREAL = static_cast<size_t>(Esst7bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esst7bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESST7B_MANIFEST;

        explicit Esst7b(const ModelDataT& data);
        ~Esst7b() override;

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
        RealT Tr_{ZERO<RealT>};
        RealT Kpa_{static_cast<RealT>(40.0)};
        RealT Kia_{ONE<RealT>};
        RealT Tia_{static_cast<RealT>(3.0)};
        RealT Tb_{ONE<RealT>};
        RealT Tc_{ONE<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Tg_{ONE<RealT>};
        RealT Kl_{ONE<RealT>};
        RealT Kh_{ONE<RealT>};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{static_cast<RealT>(-4.5)};
        RealT Vmax_{static_cast<RealT>(1.1)};
        RealT Vmin_{static_cast<RealT>(0.9)};
        IdxT  UEL_{1};
        IdxT  OEL_{1};
        RealT Ts_{static_cast<RealT>(0.01)};

        /// Derived from the parameters and the initial operating point
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT uel3_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT oel3_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

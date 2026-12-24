/**
 * @file Ieeet2.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEEET2 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET2/Ieeet2Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ieeet2`.
      enum class Ieeet2InternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        XF2, ///< \f$x_\mathrm{F2}\f$ Rate feedback lag state
        EV,  ///< \f$e_V\f$ Voltage error
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
      };

      /// External variables of a `Ieeet2`.
      enum class Ieeet2ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Ieeet2CouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type 2 brushless excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieeet2 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieeet2Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieeet2, Ieeet2Data>;

        static constexpr auto EFD = static_cast<size_t>(Ieeet2InternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(Ieeet2InternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Ieeet2InternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(Ieeet2InternalVariables::XF);
        static constexpr auto XF2 = static_cast<size_t>(Ieeet2InternalVariables::XF2);
        static constexpr auto EV  = static_cast<size_t>(Ieeet2InternalVariables::EV);
        static constexpr auto VFE = static_cast<size_t>(Ieeet2InternalVariables::VFE);

        static constexpr auto VREF  = static_cast<size_t>(Ieeet2ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ieeet2ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ieeet2ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ieeet2ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Ieeet2ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ieeet2ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = IEEET2_MANIFEST;

        explicit Ieeet2(const ModelDataT& data);
        ~Ieeet2() override;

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
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(400.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(7.3)};
        RealT Vrmin_{static_cast<RealT>(-7.3)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf1_{ONE<RealT>};
        RealT Tf2_{static_cast<RealT>(0.1)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Keff_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

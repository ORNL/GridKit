/**
 * @file Rexsys.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REXSYS exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXSYS/RexsysData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Rexsys`.
      enum class RexsysInternalVariables : size_t
      {
        VE,   ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XP,   ///< \f$x_P\f$ Field-current bridge state
        XI,   ///< \f$x_I\f$ Field-current regulator integral state
        XA,   ///< \f$x_A\f$ Voltage-regulator lag state
        XV,   ///< \f$x_V\f$ Voltage-regulator integral state
        X1,   ///< \f$x_1\f$ First lead-lag state
        X2,   ///< \f$x_2\f$ Second lead-lag state
        XF,   ///< \f$x_F\f$ Rate feedback state
        XFL,  ///< \f$x_\mathrm{FL}\f$ Feedback lead-lag state
        FLIM, ///< \f$F\f$ Limit factor
        VR,   ///< \f$VREAL\f$ Limited voltage-regulator output
        VP,   ///< \f$V_P\f$ Limited field-current bridge output
        IFE,  ///< \f$I_\mathrm{FE}\f$ Exciter field current
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Rexsys`.
      enum class RexsysExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class RexsysCouplingTerms : size_t
      {
      };

      /**
       * @brief General-purpose rotating excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Rexsys : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename RexsysData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Rexsys, RexsysData>;

        static constexpr auto VE   = static_cast<size_t>(RexsysInternalVariables::VE);
        static constexpr auto VC   = static_cast<size_t>(RexsysInternalVariables::VC);
        static constexpr auto XP   = static_cast<size_t>(RexsysInternalVariables::XP);
        static constexpr auto XI   = static_cast<size_t>(RexsysInternalVariables::XI);
        static constexpr auto XA   = static_cast<size_t>(RexsysInternalVariables::XA);
        static constexpr auto XV   = static_cast<size_t>(RexsysInternalVariables::XV);
        static constexpr auto X1   = static_cast<size_t>(RexsysInternalVariables::X1);
        static constexpr auto X2   = static_cast<size_t>(RexsysInternalVariables::X2);
        static constexpr auto XF   = static_cast<size_t>(RexsysInternalVariables::XF);
        static constexpr auto XFL  = static_cast<size_t>(RexsysInternalVariables::XFL);
        static constexpr auto FLIM = static_cast<size_t>(RexsysInternalVariables::FLIM);
        static constexpr auto VR   = static_cast<size_t>(RexsysInternalVariables::VR);
        static constexpr auto VP   = static_cast<size_t>(RexsysInternalVariables::VP);
        static constexpr auto IFE  = static_cast<size_t>(RexsysInternalVariables::IFE);
        static constexpr auto EFD  = static_cast<size_t>(RexsysInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(RexsysExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(RexsysExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(RexsysExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(RexsysExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(RexsysExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(RexsysExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(RexsysExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = REXSYS_MANIFEST;

        explicit Rexsys(const ModelDataT& data);
        ~Rexsys() override;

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
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Kvp_{static_cast<RealT>(800.0)};
        RealT Kvi_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(0.1)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Tb1_{ZERO<RealT>};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb2_{ZERO<RealT>};
        RealT Tc2_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(8.0)};
        RealT Vrmin_{static_cast<RealT>(-4.0)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Tf1_{ZERO<RealT>};
        RealT Tf2_{ZERO<RealT>};
        IdxT  Fbf_{1};
        RealT Kip_{ONE<RealT>};
        RealT Kii_{ZERO<RealT>};
        RealT Tp_{static_cast<RealT>(0.01)};
        RealT VfMax_{static_cast<RealT>(8.0)};
        RealT VfMin_{static_cast<RealT>(-4.0)};
        RealT Kh_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Kc_{static_cast<RealT>(0.05)};
        RealT Kd_{static_cast<RealT>(2.0)};
        RealT E1_{static_cast<RealT>(3.0)};
        RealT SE1_{static_cast<RealT>(0.0001)};
        RealT E2_{static_cast<RealT>(4.0)};
        RealT SE2_{static_cast<RealT>(0.001)};
        bool  Flimf_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT fb0_{ZERO<RealT>};
        RealT fb1_{ZERO<RealT>};
        RealT fb2_{ZERO<RealT>};
        RealT lim_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

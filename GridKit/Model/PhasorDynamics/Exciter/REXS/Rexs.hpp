/**
 * @file Rexs.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the REXS exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/REXS/RexsData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Rexs`.
      enum class RexsInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XP,  ///< \f$x_P\f$ Field-current bridge state
        XI,  ///< \f$x_I\f$ Field-current regulator integral state
        XA,  ///< \f$x_A\f$ Voltage-regulator lag state
        XV,  ///< \f$x_V\f$ Voltage-regulator integral state
        X1,  ///< \f$x_1\f$ First lead-lag state
        X2,  ///< \f$x_2\f$ Second lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        XFL, ///< \f$x_\mathrm{FL}\f$ Feedback lead-lag state
        EV,  ///< \f$e_V\f$ Limited voltage error
        VR,  ///< \f$VREAL\f$ Limited voltage-regulator output
        VP,  ///< \f$V_P\f$ Limited field-current bridge output
        IFE, ///< \f$I_\mathrm{FE}\f$ Exciter field current
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Rexs`.
      enum class RexsExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IR,    ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,    ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class RexsCouplingTerms : size_t
      {
      };

      /**
       * @brief General-purpose rotating excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Rexs : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename RexsData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Rexs, RexsData>;

        static constexpr auto VE  = static_cast<size_t>(RexsInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(RexsInternalVariables::VC);
        static constexpr auto XP  = static_cast<size_t>(RexsInternalVariables::XP);
        static constexpr auto XI  = static_cast<size_t>(RexsInternalVariables::XI);
        static constexpr auto XA  = static_cast<size_t>(RexsInternalVariables::XA);
        static constexpr auto XV  = static_cast<size_t>(RexsInternalVariables::XV);
        static constexpr auto X1  = static_cast<size_t>(RexsInternalVariables::X1);
        static constexpr auto X2  = static_cast<size_t>(RexsInternalVariables::X2);
        static constexpr auto XF  = static_cast<size_t>(RexsInternalVariables::XF);
        static constexpr auto XFL = static_cast<size_t>(RexsInternalVariables::XFL);
        static constexpr auto EV  = static_cast<size_t>(RexsInternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(RexsInternalVariables::VR);
        static constexpr auto VP  = static_cast<size_t>(RexsInternalVariables::VP);
        static constexpr auto IFE = static_cast<size_t>(RexsInternalVariables::IFE);
        static constexpr auto EFD = static_cast<size_t>(RexsInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(RexsExternalVariables::OMEGA);
        static constexpr auto IR    = static_cast<size_t>(RexsExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(RexsExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(RexsExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(RexsExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(RexsExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(RexsExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(RexsExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(RexsExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(RexsExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = REXS_MANIFEST;

        explicit Rexs(const ModelDataT& data);
        ~Rexs() override;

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
        RealT speed_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Kvp_{static_cast<RealT>(2800.0)};
        RealT Kvi_{ZERO<RealT>};
        RealT ViMax_{static_cast<RealT>(0.1)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Tb1_{ZERO<RealT>};
        RealT Tc1_{ZERO<RealT>};
        RealT Tb2_{ZERO<RealT>};
        RealT Tc2_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(47.0)};
        RealT Vrmin_{static_cast<RealT>(-20.0)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Tf1_{ZERO<RealT>};
        RealT Tf2_{ZERO<RealT>};
        IdxT  Fbf_{1};
        RealT Kip_{ONE<RealT>};
        RealT Kii_{ZERO<RealT>};
        RealT Tp_{ZERO<RealT>};
        RealT VfMax_{static_cast<RealT>(47.0)};
        RealT VfMin_{static_cast<RealT>(-20.0)};
        RealT Kh_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.2)};
        RealT Kc_{static_cast<RealT>(0.05)};
        RealT Kd_{static_cast<RealT>(2.0)};
        RealT E1_{static_cast<RealT>(3.0)};
        RealT SE1_{static_cast<RealT>(0.0001)};
        RealT E2_{static_cast<RealT>(4.0)};
        RealT SE2_{static_cast<RealT>(0.001)};
        RealT Nvphz_{ZERO<RealT>};
        RealT Kvphz_{ZERO<RealT>};
        bool  Flimf_{false};
        RealT Xc_{ZERO<RealT>};
        RealT VcMax_{ZERO<RealT>};
        RealT Kefd_{ZERO<RealT>};
        IdxT  Limflg_{0};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT fb0_{ZERO<RealT>};
        RealT fb1_{ZERO<RealT>};
        RealT fb2_{ZERO<RealT>};
        RealT lim_on_{ZERO<RealT>};
        RealT cmp_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

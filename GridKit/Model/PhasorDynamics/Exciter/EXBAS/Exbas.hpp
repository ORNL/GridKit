/**
 * @file Exbas.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXBAS exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXBAS/ExbasData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exbas`.
      enum class ExbasInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Exciter voltage behind commutation
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Bridge output
        XI,  ///< \f$x_I\f$ Regulator integral state
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XFL, ///< \f$x_\mathrm{FL}\f$ Feedback lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        EI,  ///< \f$e_I\f$ Regulator input
        VPI, ///< \f$V_\mathrm{PI}\f$ PI regulator output
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exbas`.
      enum class ExbasExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class ExbasCouplingTerms : size_t
      {
      };

      /**
       * @brief Basler static voltage regulator feeding a DC or AC rotating exciter.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exbas : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename ExbasData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exbas, ExbasData>;

        static constexpr auto VE  = static_cast<size_t>(ExbasInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(ExbasInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(ExbasInternalVariables::VR);
        static constexpr auto XI  = static_cast<size_t>(ExbasInternalVariables::XI);
        static constexpr auto XLL = static_cast<size_t>(ExbasInternalVariables::XLL);
        static constexpr auto XFL = static_cast<size_t>(ExbasInternalVariables::XFL);
        static constexpr auto XF  = static_cast<size_t>(ExbasInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(ExbasInternalVariables::EV);
        static constexpr auto EI  = static_cast<size_t>(ExbasInternalVariables::EI);
        static constexpr auto VPI = static_cast<size_t>(ExbasInternalVariables::VPI);
        static constexpr auto VFE = static_cast<size_t>(ExbasInternalVariables::VFE);
        static constexpr auto EFD = static_cast<size_t>(ExbasInternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(ExbasExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(ExbasExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(ExbasExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(ExbasExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(ExbasExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(ExbasExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(ExbasExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXBAS_MANIFEST;

        explicit Exbas(const ModelDataT& data);
        ~Exbas() override;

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
        RealT Kp_{static_cast<RealT>(40.0)};
        RealT Ki_{static_cast<RealT>(20.0)};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Tb_{static_cast<RealT>(0.02)};
        RealT Tc_{static_cast<RealT>(0.2)};
        RealT Vrmax_{static_cast<RealT>(7.3)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Kf_{static_cast<RealT>(0.01)};
        RealT Tf_{ONE<RealT>};
        RealT Tf1_{ZERO<RealT>};
        RealT Tf2_{ZERO<RealT>};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.38)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

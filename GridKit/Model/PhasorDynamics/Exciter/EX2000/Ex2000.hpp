/**
 * @file Ex2000.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EX2000 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EX2000/Ex2000Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ex2000`.
      enum class Ex2000InternalVariables : size_t
      {
        VE,   ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XA,   ///< \f$x_A\f$ Amplifier integral state
        XR,   ///< \f$x_R\f$ Voltage-regulator integral state
        IQ,   ///< \f$I_Q\f$ Reactive terminal current (component base)
        VSUM, ///< \f$V_\Sigma\f$ Compensated voltage reference
        VRL,  ///< \f$V_\mathrm{RL}\f$ Limited voltage reference
        EV,   ///< \f$e_V\f$ Voltage error
        VPI,  ///< \f$V_\mathrm{PI}\f$ Voltage-regulator output
        EA,   ///< \f$e_A\f$ Amplifier error
        VA,   ///< \f$V_A\f$ Amplifier output
        VR,   ///< \f$VREAL\f$ Exciter field voltage
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ex2000`.
      enum class Ex2000ExternalVariables : size_t
      {
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        FREQ, ///< \f$f\f$ Bus frequency, absolute per unit
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Ex2000CouplingTerms : size_t
      {
      };

      /**
       * @brief GE EX2000 alternator-rectifier excitation-system model with cascaded PI regulators.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ex2000 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ex2000Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ex2000, Ex2000Data>;

        static constexpr auto VE   = static_cast<size_t>(Ex2000InternalVariables::VE);
        static constexpr auto VC   = static_cast<size_t>(Ex2000InternalVariables::VC);
        static constexpr auto XA   = static_cast<size_t>(Ex2000InternalVariables::XA);
        static constexpr auto XR   = static_cast<size_t>(Ex2000InternalVariables::XR);
        static constexpr auto IQ   = static_cast<size_t>(Ex2000InternalVariables::IQ);
        static constexpr auto VSUM = static_cast<size_t>(Ex2000InternalVariables::VSUM);
        static constexpr auto VRL  = static_cast<size_t>(Ex2000InternalVariables::VRL);
        static constexpr auto EV   = static_cast<size_t>(Ex2000InternalVariables::EV);
        static constexpr auto VPI  = static_cast<size_t>(Ex2000InternalVariables::VPI);
        static constexpr auto EA   = static_cast<size_t>(Ex2000InternalVariables::EA);
        static constexpr auto VA   = static_cast<size_t>(Ex2000InternalVariables::VA);
        static constexpr auto VR   = static_cast<size_t>(Ex2000InternalVariables::VR);
        static constexpr auto VFE  = static_cast<size_t>(Ex2000InternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(Ex2000InternalVariables::EFD);

        static constexpr auto IFD   = static_cast<size_t>(Ex2000ExternalVariables::IFD);
        static constexpr auto IR    = static_cast<size_t>(Ex2000ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Ex2000ExternalVariables::II);
        static constexpr auto FREQ  = static_cast<size_t>(Ex2000ExternalVariables::FREQ);
        static constexpr auto VREF  = static_cast<size_t>(Ex2000ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ex2000ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ex2000ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ex2000ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Ex2000ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ex2000ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EX2000_MANIFEST;

        explicit Ex2000(const ModelDataT& data);
        ~Ex2000() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT freq_{ONE<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        bool  FCL_{false};
        bool  MinGate2_{false};
        RealT Kpr_{static_cast<RealT>(4.24)};
        RealT Kir_{static_cast<RealT>(4.24)};
        RealT Vrmax_{static_cast<RealT>(5.79)};
        RealT Vrmin_{static_cast<RealT>(-5.79)};
        RealT Kpa_{static_cast<RealT>(65.36)};
        RealT Kia_{static_cast<RealT>(59.69)};
        RealT VaMax_{ONE<RealT>};
        RealT VaMin_{static_cast<RealT>(-0.95)};
        RealT Kp_{static_cast<RealT>(4.96)};
        RealT Kl_{static_cast<RealT>(10.0)};
        RealT Te_{static_cast<RealT>(1.1)};
        RealT Vfemax_{static_cast<RealT>(6.9)};
        RealT Ke_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.18)};
        RealT Kd_{static_cast<RealT>(0.02)};
        RealT KF1_{static_cast<RealT>(0.212)};
        RealT KF2_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(6.3)};
        RealT SE1_{static_cast<RealT>(0.44)};
        RealT E2_{static_cast<RealT>(3.02)};
        RealT SE2_{static_cast<RealT>(0.075)};
        RealT Kvhz_{static_cast<RealT>(1.1)};
        RealT Krcc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Vemin_{ZERO<RealT>};
        RealT Reflimp_{static_cast<RealT>(1.2)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT vhz_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

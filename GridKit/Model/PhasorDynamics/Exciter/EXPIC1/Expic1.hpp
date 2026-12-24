/**
 * @file Expic1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXPIC1 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXPIC1/Expic1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Expic1`.
      enum class Expic1InternalVariables : size_t
      {
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
        ET,   ///< \f$E_T\f$ Sensed terminal voltage
        XA,   ///< \f$x_A\f$ PI regulator integral state
        XR1,  ///< \f$x_\mathrm{R1}\f$ First regulator filter state
        XR2,  ///< \f$x_\mathrm{R2}\f$ Second regulator filter state
        VF1,  ///< \f$V_\mathrm{F1}\f$ First rate feedback state
        XF2,  ///< \f$x_\mathrm{F2}\f$ Second rate feedback state
        EV,   ///< \f$e_V\f$ Voltage error
        VA,   ///< \f$V_A\f$ Limited PI regulator output
        VR,   ///< \f$VREAL\f$ Limited regulator output
        SE,   ///< \f$s_E\f$ Exciter saturation contribution
        VSRC, ///< \f$V_\mathrm{src}\f$ Magnitude of the potential and current source
        FEX,  ///< \f$F_\mathrm{ex}\f$ Rectifier loading factor
        VB,   ///< \f$V_B\f$ Rectified source voltage
      };

      /// External variables of a `Expic1`.
      enum class Expic1ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREAL,
        VIMAG,
      };

      enum class Expic1CouplingTerms : size_t
      {
      };

      /**
       * @brief Proportional-integral excitation-system model with a compound source.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Expic1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Expic1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Expic1, Expic1Data>;

        static constexpr auto EFD  = static_cast<size_t>(Expic1InternalVariables::EFD);
        static constexpr auto ET   = static_cast<size_t>(Expic1InternalVariables::ET);
        static constexpr auto XA   = static_cast<size_t>(Expic1InternalVariables::XA);
        static constexpr auto XR1  = static_cast<size_t>(Expic1InternalVariables::XR1);
        static constexpr auto XR2  = static_cast<size_t>(Expic1InternalVariables::XR2);
        static constexpr auto VF1  = static_cast<size_t>(Expic1InternalVariables::VF1);
        static constexpr auto XF2  = static_cast<size_t>(Expic1InternalVariables::XF2);
        static constexpr auto EV   = static_cast<size_t>(Expic1InternalVariables::EV);
        static constexpr auto VA   = static_cast<size_t>(Expic1InternalVariables::VA);
        static constexpr auto VR   = static_cast<size_t>(Expic1InternalVariables::VR);
        static constexpr auto SE   = static_cast<size_t>(Expic1InternalVariables::SE);
        static constexpr auto VSRC = static_cast<size_t>(Expic1InternalVariables::VSRC);
        static constexpr auto FEX  = static_cast<size_t>(Expic1InternalVariables::FEX);
        static constexpr auto VB   = static_cast<size_t>(Expic1InternalVariables::VB);

        static constexpr auto VREF  = static_cast<size_t>(Expic1ExternalVariables::VREF);
        static constexpr auto VUEL  = static_cast<size_t>(Expic1ExternalVariables::VUEL);
        static constexpr auto VS    = static_cast<size_t>(Expic1ExternalVariables::VS);
        static constexpr auto VOEL  = static_cast<size_t>(Expic1ExternalVariables::VOEL);
        static constexpr auto IR    = static_cast<size_t>(Expic1ExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Expic1ExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(Expic1ExternalVariables::IFD);
        static constexpr auto VREAL = static_cast<size_t>(Expic1ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Expic1ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXPIC1_MANIFEST;

        explicit Expic1(const ModelDataT& data);
        ~Expic1() override;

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
        RealT vuel_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(3.15)};
        RealT Ta1_{ONE<RealT>};
        RealT Vr1_{ONE<RealT>};
        RealT Vr2_{static_cast<RealT>(-0.87)};
        RealT Ta2_{static_cast<RealT>(0.01)};
        RealT Ta3_{ZERO<RealT>};
        RealT Ta4_{ZERO<RealT>};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-0.87)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf1_{ONE<RealT>};
        RealT Tf2_{static_cast<RealT>(0.1)};
        RealT Efdmax_{static_cast<RealT>(8.0)};
        RealT Efdmin_{static_cast<RealT>(-0.87)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.02)};
        RealT E1_{ZERO<RealT>};
        RealT SE1_{ZERO<RealT>};
        RealT E2_{ZERO<RealT>};
        RealT SE2_{ZERO<RealT>};
        RealT Kp_{static_cast<RealT>(6.5)};
        RealT Ki_{ZERO<RealT>};
        RealT Kc_{static_cast<RealT>(0.08)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT src_on_{ZERO<RealT>};
        RealT exc_on_{ZERO<RealT>};
        RealT Tex_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

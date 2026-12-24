/**
 * @file Esdc4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ESDC4B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Esdc4b`.
      enum class Esdc4bInternalVariables : size_t
      {
        VE,   ///< \f$V_E\f$ Exciter voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XI,   ///< \f$x_I\f$ Regulator integral state
        XD,   ///< \f$x_D\f$ Regulator derivative state
        XA,   ///< \f$x_A\f$ Amplifier state
        XF,   ///< \f$x_F\f$ Rate feedback state
        EV,   ///< \f$e_V\f$ Voltage error
        VPID, ///< \f$V_\mathrm{PID}\f$ Limited PID regulator output
        VR,   ///< \f$VREAL\f$ Limited amplifier output
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Esdc4b`.
      enum class Esdc4bExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Esdc4bCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE DC4B DC-commutator excitation-system model with a PID regulator.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Esdc4b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Esdc4bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Esdc4b, Esdc4bData>;

        static constexpr auto VE   = static_cast<size_t>(Esdc4bInternalVariables::VE);
        static constexpr auto VC   = static_cast<size_t>(Esdc4bInternalVariables::VC);
        static constexpr auto XI   = static_cast<size_t>(Esdc4bInternalVariables::XI);
        static constexpr auto XD   = static_cast<size_t>(Esdc4bInternalVariables::XD);
        static constexpr auto XA   = static_cast<size_t>(Esdc4bInternalVariables::XA);
        static constexpr auto XF   = static_cast<size_t>(Esdc4bInternalVariables::XF);
        static constexpr auto EV   = static_cast<size_t>(Esdc4bInternalVariables::EV);
        static constexpr auto VPID = static_cast<size_t>(Esdc4bInternalVariables::VPID);
        static constexpr auto VR   = static_cast<size_t>(Esdc4bInternalVariables::VR);
        static constexpr auto EFD  = static_cast<size_t>(Esdc4bInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Esdc4bExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Esdc4bExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Esdc4bExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Esdc4bExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Esdc4bExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Esdc4bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Esdc4bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = ESDC4B_MANIFEST;

        explicit Esdc4b(const ModelDataT& data);
        ~Esdc4b() override;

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
        RealT speed_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{ONE<RealT>};
        RealT Ta_{static_cast<RealT>(0.2)};
        RealT Kp_{static_cast<RealT>(80.0)};
        RealT Ki_{static_cast<RealT>(20.0)};
        RealT Kd_{static_cast<RealT>(20.0)};
        RealT Td_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(2.7)};
        RealT Vrmin_{static_cast<RealT>(-0.9)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{ZERO<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(1.75)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(2.33)};
        RealT SE2_{static_cast<RealT>(0.27)};
        RealT Vemin_{ZERO<RealT>};
        IdxT  OEL_{0};
        IdxT  UEL_{0};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

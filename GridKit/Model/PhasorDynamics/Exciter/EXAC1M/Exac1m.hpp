/**
 * @file Exac1m.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC1M exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC1M/Exac1mData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac1m`.
      enum class Exac1mInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        VT1,   ///< \f$V_{T1}\f$ Filtered field-current feedback
        XF,    ///< \f$x_F\f$ Rate feedback state
        X2,    ///< \f$x_2\f$ Second lead-lag state
        X1,    ///< \f$x_1\f$ First lead-lag state
        EV,    ///< \f$e_V\f$ Voltage error
        VR,    ///< \f$VREAL\f$ Voltage-regulator output
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac1m`.
      enum class Exac1mExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        IREF,  ///< \f$I_\mathrm{ref}\f$ Field-current reference
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exac1mCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type AC1A alternator-rectifier excitation-system model, PSLF form.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac1m : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac1mData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac1m, Exac1mData>;

        static constexpr auto VE    = static_cast<size_t>(Exac1mInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Exac1mInternalVariables::VC);
        static constexpr auto VT1   = static_cast<size_t>(Exac1mInternalVariables::VT1);
        static constexpr auto XF    = static_cast<size_t>(Exac1mInternalVariables::XF);
        static constexpr auto X2    = static_cast<size_t>(Exac1mInternalVariables::X2);
        static constexpr auto X1    = static_cast<size_t>(Exac1mInternalVariables::X1);
        static constexpr auto EV    = static_cast<size_t>(Exac1mInternalVariables::EV);
        static constexpr auto VR    = static_cast<size_t>(Exac1mInternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(Exac1mInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Exac1mInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Exac1mInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac1mExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac1mExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac1mExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac1mExternalVariables::VS);
        static constexpr auto IREF  = static_cast<size_t>(Exac1mExternalVariables::IREF);
        static constexpr auto VUEL  = static_cast<size_t>(Exac1mExternalVariables::VUEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac1mExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac1mExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC1M_MANIFEST;

        explicit Exac1m(const ModelDataT& data);
        ~Exac1m() override;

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
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT iref_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Ta_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(5.0)};
        RealT Tc_{ZERO<RealT>};
        RealT Td_{static_cast<RealT>(0.02)};
        RealT K1_{static_cast<RealT>(400.0)};
        RealT T1_{static_cast<RealT>(0.02)};
        RealT K2_{ONE<RealT>};
        RealT Kf_{ONE<RealT>};
        RealT Tf_{ONE<RealT>};
        RealT Vrmax_{static_cast<RealT>(15.0)};
        RealT Vrmin_{static_cast<RealT>(-12.0)};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT Kc_{static_cast<RealT>(0.2)};
        RealT Kd_{static_cast<RealT>(0.38)};
        RealT Ke_{ONE<RealT>};
        bool  Spdmlt_{true};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

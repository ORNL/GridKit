/**
 * @file Exdc2ge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXDC2GE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2GE/Exdc2geData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exdc2ge`.
      enum class Exdc2geInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XA,   ///< \f$x_A\f$ Voltage-regulator state
        XF,   ///< \f$x_F\f$ Rate feedback state
        XF2,  ///< \f$x_\mathrm{F2}\f$ Rate feedback lag state
        EV,   ///< \f$e_V\f$ Voltage error
        VR,   ///< \f$VREAL\f$ Limited voltage-regulator output
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exdc2ge`.
      enum class Exdc2geExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exdc2geCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type DC2 DC-commutator excitation-system model with two rate feedback lags.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exdc2ge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exdc2geData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exdc2ge, Exdc2geData>;

        static constexpr auto EFDP = static_cast<size_t>(Exdc2geInternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(Exdc2geInternalVariables::VC);
        static constexpr auto XLL  = static_cast<size_t>(Exdc2geInternalVariables::XLL);
        static constexpr auto XA   = static_cast<size_t>(Exdc2geInternalVariables::XA);
        static constexpr auto XF   = static_cast<size_t>(Exdc2geInternalVariables::XF);
        static constexpr auto XF2  = static_cast<size_t>(Exdc2geInternalVariables::XF2);
        static constexpr auto EV   = static_cast<size_t>(Exdc2geInternalVariables::EV);
        static constexpr auto VR   = static_cast<size_t>(Exdc2geInternalVariables::VR);
        static constexpr auto VFE  = static_cast<size_t>(Exdc2geInternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(Exdc2geInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exdc2geExternalVariables::OMEGA);
        static constexpr auto VREF  = static_cast<size_t>(Exdc2geExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exdc2geExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exdc2geExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exdc2geExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exdc2geExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exdc2geExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXDC2GE_MANIFEST;

        explicit Exdc2ge(const ModelDataT& data);
        ~Exdc2ge() override;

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
        RealT Ka_{static_cast<RealT>(300.0)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Vrmax_{static_cast<RealT>(4.95)};
        RealT Vrmin_{static_cast<RealT>(-4.9)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.33)};
        RealT Kf_{static_cast<RealT>(0.1)};
        RealT Tf1_{static_cast<RealT>(0.675)};
        RealT Tf2_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(3.05)};
        RealT SE1_{static_cast<RealT>(0.279)};
        RealT E2_{static_cast<RealT>(2.29)};
        RealT SE2_{static_cast<RealT>(0.117)};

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

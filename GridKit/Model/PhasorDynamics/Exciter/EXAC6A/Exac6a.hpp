/**
 * @file Exac6a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the EXAC6A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXAC6A/Exac6aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Exac6a`.
      enum class Exac6aInternalVariables : size_t
      {
        VE,    ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,    ///< \f$V_C\f$ Filtered terminal voltage
        XA,    ///< \f$x_A\f$ Voltage-regulator state
        XLL,   ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XH,    ///< \f$x_H\f$ Field-current limiter state
        EV,    ///< \f$e_V\f$ Voltage error
        VA,    ///< \f$V_A\f$ Voltage-regulator output
        VR,    ///< \f$VREAL\f$ Exciter field voltage
        VFE,   ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        VRECT, ///< \f$V_\mathrm{rect}\f$ Rectifier output voltage
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Exac6a`.
      enum class Exac6aExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        IFD,   ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF,  ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,    ///< \f$V_S\f$ Stabilizer input signal
        VUEL,  ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,  ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Exac6aCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE type AC6A alternator-rectifier excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Exac6a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Exac6aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Exac6a, Exac6aData>;

        static constexpr auto VE    = static_cast<size_t>(Exac6aInternalVariables::VE);
        static constexpr auto VC    = static_cast<size_t>(Exac6aInternalVariables::VC);
        static constexpr auto XA    = static_cast<size_t>(Exac6aInternalVariables::XA);
        static constexpr auto XLL   = static_cast<size_t>(Exac6aInternalVariables::XLL);
        static constexpr auto XH    = static_cast<size_t>(Exac6aInternalVariables::XH);
        static constexpr auto EV    = static_cast<size_t>(Exac6aInternalVariables::EV);
        static constexpr auto VA    = static_cast<size_t>(Exac6aInternalVariables::VA);
        static constexpr auto VR    = static_cast<size_t>(Exac6aInternalVariables::VR);
        static constexpr auto VFE   = static_cast<size_t>(Exac6aInternalVariables::VFE);
        static constexpr auto VRECT = static_cast<size_t>(Exac6aInternalVariables::VRECT);
        static constexpr auto EFD   = static_cast<size_t>(Exac6aInternalVariables::EFD);

        static constexpr auto OMEGA = static_cast<size_t>(Exac6aExternalVariables::OMEGA);
        static constexpr auto IFD   = static_cast<size_t>(Exac6aExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(Exac6aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Exac6aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Exac6aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Exac6aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Exac6aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Exac6aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = EXAC6A_MANIFEST;

        explicit Exac6a(const ModelDataT& data);
        ~Exac6a() override;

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
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Ka_{static_cast<RealT>(536.0)};
        RealT Ta_{static_cast<RealT>(0.086)};
        RealT Tk_{static_cast<RealT>(0.18)};
        RealT Tb_{static_cast<RealT>(9.0)};
        RealT Tc_{static_cast<RealT>(3.0)};
        RealT VaMax_{static_cast<RealT>(75.0)};
        RealT VaMin_{static_cast<RealT>(-75.0)};
        RealT Vrmax_{static_cast<RealT>(44.0)};
        RealT Vrmin_{static_cast<RealT>(-36.0)};
        RealT Te_{ONE<RealT>};
        RealT Kh_{static_cast<RealT>(92.0)};
        RealT Tj_{static_cast<RealT>(0.02)};
        RealT Th_{static_cast<RealT>(0.08)};
        RealT Vfelim_{static_cast<RealT>(19.0)};
        RealT Vhmax_{static_cast<RealT>(75.0)};
        RealT Kc_{static_cast<RealT>(0.173)};
        RealT Kd_{static_cast<RealT>(1.91)};
        RealT Ke_{static_cast<RealT>(1.6)};
        RealT E1_{static_cast<RealT>(7.4)};
        RealT SE1_{static_cast<RealT>(0.214)};
        RealT E2_{static_cast<RealT>(5.55)};
        RealT SE2_{static_cast<RealT>(0.044)};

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

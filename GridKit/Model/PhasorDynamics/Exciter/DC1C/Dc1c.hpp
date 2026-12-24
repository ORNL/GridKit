/**
 * @file Dc1c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the DC1C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC1C/Dc1cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Dc1c`.
      enum class Dc1cInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Exciter voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VR,  ///< \f$VREAL\f$ Regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        EV,  ///< \f$e_V\f$ Voltage error
        VHV, ///< \f$V_\mathrm{HV}\f$ High-value gate output
        VLV, ///< \f$V_\mathrm{LV}\f$ Low-value gate output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Dc1c`.
      enum class Dc1cExternalVariables : size_t
      {
        OMEGA,   ///< \f$\omega\f$ Machine speed deviation
        VREF,    ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,      ///< \f$V_S\f$ Stabilizer input signal
        VUEL,    ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL,    ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VSCL,    ///< \f$V_\mathrm{scl}\f$ Stator-current limiter summation input
        VSCLUEL, ///< \f$V_\mathrm{sclu}\f$ Stator-current limiter under-excitation gate input
        VSCLOEL, ///< \f$V_\mathrm{sclo}\f$ Stator-current limiter over-excitation gate input
        VREAL,
        VIMAG,
      };

      enum class Dc1cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE DC1C DC-commutator excitation-system model with selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Dc1c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Dc1cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Dc1c, Dc1cData>;

        static constexpr auto VE  = static_cast<size_t>(Dc1cInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(Dc1cInternalVariables::VC);
        static constexpr auto VR  = static_cast<size_t>(Dc1cInternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(Dc1cInternalVariables::XF);
        static constexpr auto XLL = static_cast<size_t>(Dc1cInternalVariables::XLL);
        static constexpr auto EV  = static_cast<size_t>(Dc1cInternalVariables::EV);
        static constexpr auto VHV = static_cast<size_t>(Dc1cInternalVariables::VHV);
        static constexpr auto VLV = static_cast<size_t>(Dc1cInternalVariables::VLV);
        static constexpr auto EFD = static_cast<size_t>(Dc1cInternalVariables::EFD);

        static constexpr auto OMEGA   = static_cast<size_t>(Dc1cExternalVariables::OMEGA);
        static constexpr auto VREF    = static_cast<size_t>(Dc1cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Dc1cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Dc1cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Dc1cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Dc1cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Dc1cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Dc1cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Dc1cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Dc1cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = DC1C_MANIFEST;

        explicit Dc1c(const ModelDataT& data);
        ~Dc1c() override;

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
        RealT vscl_{ZERO<RealT>};
        RealT vscluel_{ZERO<RealT>};
        RealT vscloel_{ZERO<RealT>};
        IdxT  OEL_{1};
        IdxT  UEL_{1};
        IdxT  SCL_{1};
        RealT Tr_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(40.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT Ke_{static_cast<RealT>(0.1)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf1_{static_cast<RealT>(0.7)};
        RealT E1_{static_cast<RealT>(2.8)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(3.7)};
        RealT SE2_{static_cast<RealT>(0.33)};
        RealT Vemax_{static_cast<RealT>(99.0)};
        RealT Vemin_{ZERO<RealT>};
        bool  Spdmlt_{false};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
        RealT spd_on_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};
        RealT vscluel_on_{ZERO<RealT>};
        RealT vscloel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

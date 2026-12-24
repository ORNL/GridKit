/**
 * @file Ac4c.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the AC4C exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/AC4C/Ac4cData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ac4c`.
      enum class Ac4cInternalVariables : size_t
      {
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        VI,  ///< \f$VIMAG\f$ Limited voltage error
        VHV, ///< \f$V_\mathrm{HV}\f$ High-value gate output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ac4c`.
      enum class Ac4cExternalVariables : size_t
      {
        IFD,     ///< \f$I_\mathrm{fd}\f$ Machine field current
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

      enum class Ac4cCouplingTerms : size_t
      {
      };

      /**
       * @brief IEEE AC4C alternator-supplied controlled-rectifier excitation-system model with selectable limiter inputs.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ac4c : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ac4cData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ac4c, Ac4cData>;

        static constexpr auto VR  = static_cast<size_t>(Ac4cInternalVariables::VR);
        static constexpr auto VC  = static_cast<size_t>(Ac4cInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(Ac4cInternalVariables::XLL);
        static constexpr auto VI  = static_cast<size_t>(Ac4cInternalVariables::VI);
        static constexpr auto VHV = static_cast<size_t>(Ac4cInternalVariables::VHV);
        static constexpr auto EFD = static_cast<size_t>(Ac4cInternalVariables::EFD);

        static constexpr auto IFD     = static_cast<size_t>(Ac4cExternalVariables::IFD);
        static constexpr auto VREF    = static_cast<size_t>(Ac4cExternalVariables::VREF);
        static constexpr auto VS      = static_cast<size_t>(Ac4cExternalVariables::VS);
        static constexpr auto VUEL    = static_cast<size_t>(Ac4cExternalVariables::VUEL);
        static constexpr auto VOEL    = static_cast<size_t>(Ac4cExternalVariables::VOEL);
        static constexpr auto VSCL    = static_cast<size_t>(Ac4cExternalVariables::VSCL);
        static constexpr auto VSCLUEL = static_cast<size_t>(Ac4cExternalVariables::VSCLUEL);
        static constexpr auto VSCLOEL = static_cast<size_t>(Ac4cExternalVariables::VSCLOEL);
        static constexpr auto VREAL   = static_cast<size_t>(Ac4cExternalVariables::VREAL);
        static constexpr auto VIMAG   = static_cast<size_t>(Ac4cExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = AC4C_MANIFEST;

        explicit Ac4c(const ModelDataT& data);
        ~Ac4c() override;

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
        RealT ifd_{ZERO<RealT>};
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
        RealT ViMax_{static_cast<RealT>(10.0)};
        RealT ViMin_{static_cast<RealT>(-10.0)};
        RealT Tc_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.015)};
        RealT Vrmax_{static_cast<RealT>(5.64)};
        RealT Vrmin_{static_cast<RealT>(-4.53)};
        RealT Kc_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT uel1_{ZERO<RealT>};
        RealT uel2_{ZERO<RealT>};
        RealT oel1_{ZERO<RealT>};
        RealT oel2_{ZERO<RealT>};
        RealT scl1_{ZERO<RealT>};
        RealT scl2_{ZERO<RealT>};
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

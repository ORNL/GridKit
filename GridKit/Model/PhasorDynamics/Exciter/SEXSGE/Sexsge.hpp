/**
 * @file Sexsge.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the SEXSGE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/SexsgeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Sexsge`.
      enum class SexsgeInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter lag output
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        XLL,  ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XI,   ///< \f$x_I\f$ Integral state
        EV,   ///< \f$e_V\f$ Voltage error
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Sexsge`.
      enum class SexsgeExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VR,
        VI,
      };

      enum class SexsgeCouplingTerms : size_t
      {
      };

      /**
       * @brief PSLF form of the simplified excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Sexsge : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename SexsgeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Sexsge, SexsgeData>;

        static constexpr auto EFDP = static_cast<size_t>(SexsgeInternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(SexsgeInternalVariables::VC);
        static constexpr auto XLL  = static_cast<size_t>(SexsgeInternalVariables::XLL);
        static constexpr auto XI   = static_cast<size_t>(SexsgeInternalVariables::XI);
        static constexpr auto EV   = static_cast<size_t>(SexsgeInternalVariables::EV);
        static constexpr auto EFD  = static_cast<size_t>(SexsgeInternalVariables::EFD);

        static constexpr auto VREF = static_cast<size_t>(SexsgeExternalVariables::VREF);
        static constexpr auto VS   = static_cast<size_t>(SexsgeExternalVariables::VS);
        static constexpr auto VUEL = static_cast<size_t>(SexsgeExternalVariables::VUEL);
        static constexpr auto VOEL = static_cast<size_t>(SexsgeExternalVariables::VOEL);
        static constexpr auto VR   = static_cast<size_t>(SexsgeExternalVariables::VR);
        static constexpr auto VI   = static_cast<size_t>(SexsgeExternalVariables::VI);

      public:
        static constexpr const auto& manifest = SEXSGE_MANIFEST;

        explicit Sexsge(const ModelDataT& data);
        ~Sexsge() override;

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
        RealT vs_{ZERO<RealT>};
        RealT vuel_{ZERO<RealT>};
        RealT voel_{ZERO<RealT>};
        RealT Ta_{ONE<RealT>};
        RealT Tb_{static_cast<RealT>(10.0)};
        RealT K_{static_cast<RealT>(100.0)};
        RealT Te_{static_cast<RealT>(0.05)};
        RealT Emin_{static_cast<RealT>(-5.0)};
        RealT Emax_{static_cast<RealT>(6.0)};
        RealT Kc_{ONE<RealT>};
        RealT Tc_{static_cast<RealT>(5.0)};
        RealT Efdmin_{static_cast<RealT>(-4.5)};
        RealT Efdmax_{static_cast<RealT>(5.5)};
        RealT Tr_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

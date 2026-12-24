/**
 * @file Bbsex1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BBSEX1 exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BBSEX1/Bbsex1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bbsex1`.
      enum class Bbsex1InternalVariables : size_t
      {
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XB,  ///< \f$x_B\f$ Regulator feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VR,  ///< \f$VREAL\f$ Regulator output
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bbsex1`.
      enum class Bbsex1ExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Bbsex1CouplingTerms : size_t
      {
      };

      /**
       * @brief Transformer-fed excitation-system model with transient gain reduction in the regulator feedback.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bbsex1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Bbsex1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bbsex1, Bbsex1Data>;

        static constexpr auto VC  = static_cast<size_t>(Bbsex1InternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(Bbsex1InternalVariables::XLL);
        static constexpr auto XB  = static_cast<size_t>(Bbsex1InternalVariables::XB);
        static constexpr auto EV  = static_cast<size_t>(Bbsex1InternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(Bbsex1InternalVariables::VR);
        static constexpr auto EFD = static_cast<size_t>(Bbsex1InternalVariables::EFD);

        static constexpr auto VREF  = static_cast<size_t>(Bbsex1ExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Bbsex1ExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Bbsex1ExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Bbsex1ExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Bbsex1ExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Bbsex1ExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BBSEX1_MANIFEST;

        explicit Bbsex1(const ModelDataT& data);
        ~Bbsex1() override;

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
        RealT Tf_{static_cast<RealT>(0.02)};
        RealT K_{static_cast<RealT>(200.0)};
        RealT T1_{static_cast<RealT>(10.0)};
        RealT T2_{ONE<RealT>};
        RealT T3_{static_cast<RealT>(0.05)};
        RealT T4_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(6.0)};
        RealT Vrmin_{static_cast<RealT>(-5.0)};
        RealT Eefmax_{static_cast<RealT>(5.5)};
        RealT Eefmin_{static_cast<RealT>(-4.5)};
        IdxT  Switch_{0};

        /// Derived from the parameters and the initial operating point
        RealT sw_on_{ZERO<RealT>};
        RealT Kt_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

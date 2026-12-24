/**
 * @file Bpaea.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAEA exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEA/BpaeaData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaea`.
      enum class BpaeaInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered terminal voltage
        VA,  ///< \f$V_A\f$ Voltage-regulator amplifier output
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
      };

      /// External variables of a `Bpaea`.
      enum class BpaeaExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpaeaCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type EA continuously acting DC rotating excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaea : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaeaData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaea, BpaeaData>;

        static constexpr auto EFD = static_cast<size_t>(BpaeaInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(BpaeaInternalVariables::VC);
        static constexpr auto VA  = static_cast<size_t>(BpaeaInternalVariables::VA);
        static constexpr auto VR  = static_cast<size_t>(BpaeaInternalVariables::VR);
        static constexpr auto XF  = static_cast<size_t>(BpaeaInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpaeaInternalVariables::EV);
        static constexpr auto VFE = static_cast<size_t>(BpaeaInternalVariables::VFE);

        static constexpr auto VREF  = static_cast<size_t>(BpaeaExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpaeaExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpaeaExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpaeaExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAEA_MANIFEST;

        explicit Bpaea(const ModelDataT& data);
        ~Bpaea() override;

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
        RealT Tr_{static_cast<RealT>(0.02)};
        RealT Ka_{static_cast<RealT>(40.0)};
        RealT Ta_{static_cast<RealT>(0.1)};
        RealT Ta1_{static_cast<RealT>(0.02)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT Ke_{static_cast<RealT>(0.1)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT E1_{static_cast<RealT>(2.8)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(3.7)};
        RealT SE2_{static_cast<RealT>(0.33)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{static_cast<RealT>(0.7)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

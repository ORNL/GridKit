/**
 * @file Bpafe.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFE exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFE/BpafeData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpafe`.
      enum class BpafeInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        VRH, ///< \f$V_\mathrm{RH}\f$ Rheostat setting
        VL,  ///< \f$V_L\f$ Rheostat setting or minimum output with closed lower contacts
        VR,  ///< \f$VREAL\f$ Regulator output
      };

      /// External variables of a `Bpafe`.
      enum class BpafeExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VREAL,
        VIMAG,
      };

      enum class BpafeCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FE WSCC type E (DC3) excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpafe : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpafeData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpafe, BpafeData>;

        static constexpr auto EFD = static_cast<size_t>(BpafeInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(BpafeInternalVariables::VC);
        static constexpr auto VRH = static_cast<size_t>(BpafeInternalVariables::VRH);
        static constexpr auto VL  = static_cast<size_t>(BpafeInternalVariables::VL);
        static constexpr auto VR  = static_cast<size_t>(BpafeInternalVariables::VR);

        static constexpr auto IR    = static_cast<size_t>(BpafeExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpafeExternalVariables::II);
        static constexpr auto VREF  = static_cast<size_t>(BpafeExternalVariables::VREF);
        static constexpr auto VREAL = static_cast<size_t>(BpafeExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpafeExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFE_MANIFEST;

        explicit Bpafe(const ModelDataT& data);
        ~Bpafe() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Kv_{static_cast<RealT>(0.05)};
        RealT Trh_{static_cast<RealT>(60.0)};
        RealT Vrmax_{static_cast<RealT>(5.0)};
        RealT Vrmin_{ZERO<RealT>};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(3.375)};
        RealT SE1_{static_cast<RealT>(0.267)};
        RealT E2_{static_cast<RealT>(3.15)};
        RealT SE2_{static_cast<RealT>(0.068)};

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

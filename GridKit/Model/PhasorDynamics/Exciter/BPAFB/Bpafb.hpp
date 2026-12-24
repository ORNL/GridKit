/**
 * @file Bpafb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFB exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFB/BpafbData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpafb`.
      enum class BpafbInternalVariables : size_t
      {
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XA,  ///< \f$x_A\f$ Voltage-regulator state
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VR,  ///< \f$VREAL\f$ Voltage-regulator output
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
      };

      /// External variables of a `Bpafb`.
      enum class BpafbExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpafbCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FB WSCC type B (DC2) excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpafb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpafbData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpafb, BpafbData>;

        static constexpr auto EFD = static_cast<size_t>(BpafbInternalVariables::EFD);
        static constexpr auto VC  = static_cast<size_t>(BpafbInternalVariables::VC);
        static constexpr auto XLL = static_cast<size_t>(BpafbInternalVariables::XLL);
        static constexpr auto XA  = static_cast<size_t>(BpafbInternalVariables::XA);
        static constexpr auto XF  = static_cast<size_t>(BpafbInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpafbInternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(BpafbInternalVariables::VR);
        static constexpr auto VFE = static_cast<size_t>(BpafbInternalVariables::VFE);

        static constexpr auto IR    = static_cast<size_t>(BpafbExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpafbExternalVariables::II);
        static constexpr auto VREF  = static_cast<size_t>(BpafbExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpafbExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpafbExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpafbExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFB_MANIFEST;

        explicit Bpafb(const ModelDataT& data);
        ~Bpafb() override;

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
        RealT vs_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(300.0)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(4.95)};
        RealT Vrmin_{static_cast<RealT>(-4.9)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(1.33)};
        RealT E1_{static_cast<RealT>(3.05)};
        RealT SE1_{static_cast<RealT>(0.279)};
        RealT E2_{static_cast<RealT>(2.29)};
        RealT SE2_{static_cast<RealT>(0.117)};
        RealT Kf_{static_cast<RealT>(0.1)};
        RealT Tf_{static_cast<RealT>(0.675)};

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

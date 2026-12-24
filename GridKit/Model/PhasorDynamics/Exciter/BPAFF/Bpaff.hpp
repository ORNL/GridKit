/**
 * @file Bpaff.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAFF exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFF/BpaffData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaff`.
      enum class BpaffInternalVariables : size_t
      {
        VE,  ///< \f$V_E\f$ Alternator voltage behind commutation
        VC,  ///< \f$V_C\f$ Filtered compensated voltage
        VA,  ///< \f$V_A\f$ Voltage-amplifier output
        XLL, ///< \f$x_\mathrm{LL}\f$ Lead-lag state
        XF,  ///< \f$x_F\f$ Rate feedback state
        EV,  ///< \f$e_V\f$ Voltage error
        VR,  ///< \f$VREAL\f$ Exciter field voltage
        VFE, ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpaff`.
      enum class BpaffExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        IFD,  ///< \f$I_\mathrm{fd}\f$ Machine field current
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpaffCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type FF WSCC type F (AC2) excitation-system model.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaff : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaffData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaff, BpaffData>;

        static constexpr auto VE  = static_cast<size_t>(BpaffInternalVariables::VE);
        static constexpr auto VC  = static_cast<size_t>(BpaffInternalVariables::VC);
        static constexpr auto VA  = static_cast<size_t>(BpaffInternalVariables::VA);
        static constexpr auto XLL = static_cast<size_t>(BpaffInternalVariables::XLL);
        static constexpr auto XF  = static_cast<size_t>(BpaffInternalVariables::XF);
        static constexpr auto EV  = static_cast<size_t>(BpaffInternalVariables::EV);
        static constexpr auto VR  = static_cast<size_t>(BpaffInternalVariables::VR);
        static constexpr auto VFE = static_cast<size_t>(BpaffInternalVariables::VFE);
        static constexpr auto EFD = static_cast<size_t>(BpaffInternalVariables::EFD);

        static constexpr auto IR    = static_cast<size_t>(BpaffExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(BpaffExternalVariables::II);
        static constexpr auto IFD   = static_cast<size_t>(BpaffExternalVariables::IFD);
        static constexpr auto VREF  = static_cast<size_t>(BpaffExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpaffExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpaffExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpaffExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAFF_MANIFEST;

        explicit Bpaff(const ModelDataT& data);
        ~Bpaff() override;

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
        RealT ir_{ZERO<RealT>};
        RealT ii_{ZERO<RealT>};
        RealT ifd_{ZERO<RealT>};
        RealT vref_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Rc_{ZERO<RealT>};
        RealT Xc_{ZERO<RealT>};
        RealT Tr_{ZERO<RealT>};
        RealT Tb_{ZERO<RealT>};
        RealT Tc_{ZERO<RealT>};
        RealT Ka_{static_cast<RealT>(400.0)};
        RealT Ta_{static_cast<RealT>(0.01)};
        RealT VaMax_{static_cast<RealT>(8.0)};
        RealT VaMin_{static_cast<RealT>(-8.0)};
        RealT Kb_{static_cast<RealT>(25.0)};
        RealT Vrmax_{static_cast<RealT>(105.0)};
        RealT Vrmin_{static_cast<RealT>(-95.0)};
        RealT Te_{static_cast<RealT>(0.6)};
        RealT Kl_{static_cast<RealT>(10.0)};
        RealT VLr_{static_cast<RealT>(4.4)};
        RealT Kh_{ONE<RealT>};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf_{ONE<RealT>};
        RealT Kc_{static_cast<RealT>(0.28)};
        RealT Kd_{static_cast<RealT>(0.35)};
        RealT Ke_{ONE<RealT>};
        RealT E1_{static_cast<RealT>(4.4)};
        RealT SE1_{static_cast<RealT>(0.037)};
        RealT E2_{static_cast<RealT>(3.3)};
        RealT SE2_{static_cast<RealT>(0.012)};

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

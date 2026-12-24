/**
 * @file Bpaeb.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAEB exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEB/BpaebData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaeb`.
      enum class BpaebInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VC,   ///< \f$V_C\f$ Filtered terminal voltage
        VA,   ///< \f$V_A\f$ Voltage-regulator amplifier output
        VR,   ///< \f$VREAL\f$ Voltage-regulator output
        XF,   ///< \f$x_F\f$ Rate feedback state
        XF1,  ///< \f$x_\mathrm{F1}\f$ Rate feedback input state
        EV,   ///< \f$e_V\f$ Voltage error
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpaeb`.
      enum class BpaebExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpaebCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type EB Westinghouse brushless excitation-system model before 1967.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaeb : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaebData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaeb, BpaebData>;

        static constexpr auto EFDP = static_cast<size_t>(BpaebInternalVariables::EFDP);
        static constexpr auto VC   = static_cast<size_t>(BpaebInternalVariables::VC);
        static constexpr auto VA   = static_cast<size_t>(BpaebInternalVariables::VA);
        static constexpr auto VR   = static_cast<size_t>(BpaebInternalVariables::VR);
        static constexpr auto XF   = static_cast<size_t>(BpaebInternalVariables::XF);
        static constexpr auto XF1  = static_cast<size_t>(BpaebInternalVariables::XF1);
        static constexpr auto EV   = static_cast<size_t>(BpaebInternalVariables::EV);
        static constexpr auto VFE  = static_cast<size_t>(BpaebInternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(BpaebInternalVariables::EFD);

        static constexpr auto VREF  = static_cast<size_t>(BpaebExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpaebExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpaebExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpaebExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAEB_MANIFEST;

        explicit Bpaeb(const ModelDataT& data);
        ~Bpaeb() override;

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
        RealT Ka_{static_cast<RealT>(100.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Ta1_{static_cast<RealT>(0.01)};
        RealT Vrmax_{static_cast<RealT>(7.3)};
        RealT Vrmin_{static_cast<RealT>(-7.3)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT Efdmax_{static_cast<RealT>(5.0)};
        RealT Kf_{static_cast<RealT>(0.03)};
        RealT Tf_{ONE<RealT>};
        RealT Tf1_{static_cast<RealT>(0.1)};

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

/**
 * @file Bpaec.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BPAEC exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAEC/BpaecData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Bpaec`.
      enum class BpaecInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VA,   ///< \f$V_A\f$ Voltage-regulator amplifier output
        VR,   ///< \f$VREAL\f$ Voltage-regulator output
        XF,   ///< \f$x_F\f$ Rate feedback state
        EV,   ///< \f$e_V\f$ Voltage error
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Bpaec`.
      enum class BpaecExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class BpaecCouplingTerms : size_t
      {
      };

      /**
       * @brief BPA type EC Westinghouse brushless excitation-system model since 1966.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bpaec : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename BpaecData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bpaec, BpaecData>;

        static constexpr auto EFDP = static_cast<size_t>(BpaecInternalVariables::EFDP);
        static constexpr auto VA   = static_cast<size_t>(BpaecInternalVariables::VA);
        static constexpr auto VR   = static_cast<size_t>(BpaecInternalVariables::VR);
        static constexpr auto XF   = static_cast<size_t>(BpaecInternalVariables::XF);
        static constexpr auto EV   = static_cast<size_t>(BpaecInternalVariables::EV);
        static constexpr auto VFE  = static_cast<size_t>(BpaecInternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(BpaecInternalVariables::EFD);

        static constexpr auto VREF  = static_cast<size_t>(BpaecExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(BpaecExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(BpaecExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(BpaecExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = BPAEC_MANIFEST;

        explicit Bpaec(const ModelDataT& data);
        ~Bpaec() override;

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
        RealT Ka_{static_cast<RealT>(200.0)};
        RealT Ta_{static_cast<RealT>(0.02)};
        RealT Ta1_{static_cast<RealT>(0.02)};
        RealT Vrmax_{static_cast<RealT>(7.3)};
        RealT Vrmin_{static_cast<RealT>(-7.3)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT E1_{static_cast<RealT>(4.18)};
        RealT SE1_{static_cast<RealT>(0.1)};
        RealT E2_{static_cast<RealT>(3.14)};
        RealT SE2_{static_cast<RealT>(0.03)};
        RealT Efdmax_{static_cast<RealT>(5.0)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};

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

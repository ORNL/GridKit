/**
 * @file Ieet1a.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEET1A exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1A/Ieet1aData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ieet1a`.
      enum class Ieet1aInternalVariables : size_t
      {
        EFDP, ///< \f$E_\mathrm{fd}'\f$ Exciter field voltage
        VR,   ///< \f$VREAL\f$ Voltage-regulator output
        XF,   ///< \f$x_F\f$ Rate feedback state
        EV,   ///< \f$e_V\f$ Voltage error
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
      };

      /// External variables of a `Ieet1a`.
      enum class Ieet1aExternalVariables : size_t
      {
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VUEL, ///< \f$V_\mathrm{uel}\f$ Under-excitation limiter input
        VOEL, ///< \f$V_\mathrm{oel}\f$ Over-excitation limiter input
        VREAL,
        VIMAG,
      };

      enum class Ieet1aCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type 1 excitation-system model with field-voltage limits.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieet1a : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieet1aData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieet1a, Ieet1aData>;

        static constexpr auto EFDP = static_cast<size_t>(Ieet1aInternalVariables::EFDP);
        static constexpr auto VR   = static_cast<size_t>(Ieet1aInternalVariables::VR);
        static constexpr auto XF   = static_cast<size_t>(Ieet1aInternalVariables::XF);
        static constexpr auto EV   = static_cast<size_t>(Ieet1aInternalVariables::EV);
        static constexpr auto VFE  = static_cast<size_t>(Ieet1aInternalVariables::VFE);
        static constexpr auto EFD  = static_cast<size_t>(Ieet1aInternalVariables::EFD);

        static constexpr auto VREF  = static_cast<size_t>(Ieet1aExternalVariables::VREF);
        static constexpr auto VS    = static_cast<size_t>(Ieet1aExternalVariables::VS);
        static constexpr auto VUEL  = static_cast<size_t>(Ieet1aExternalVariables::VUEL);
        static constexpr auto VOEL  = static_cast<size_t>(Ieet1aExternalVariables::VOEL);
        static constexpr auto VREAL = static_cast<size_t>(Ieet1aExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ieet1aExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = IEET1A_MANIFEST;

        explicit Ieet1a(const ModelDataT& data);
        ~Ieet1a() override;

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
        RealT Ka_{static_cast<RealT>(100.0)};
        RealT Ta_{static_cast<RealT>(0.05)};
        RealT Vrmax_{static_cast<RealT>(6.6)};
        RealT Vrmin_{static_cast<RealT>(-6.6)};
        RealT Ke_{ONE<RealT>};
        RealT Te_{static_cast<RealT>(0.8)};
        RealT Kf_{static_cast<RealT>(0.05)};
        RealT Tf_{ONE<RealT>};
        RealT Efdmin_{ZERO<RealT>};
        RealT E1_{static_cast<RealT>(3.15)};
        RealT SE1_{static_cast<RealT>(0.05)};
        RealT Efdmax_{static_cast<RealT>(4.2)};
        RealT SE2_{static_cast<RealT>(0.3)};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Keff_{ZERO<RealT>};
        RealT vuel_on_{ZERO<RealT>};
        RealT voel_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

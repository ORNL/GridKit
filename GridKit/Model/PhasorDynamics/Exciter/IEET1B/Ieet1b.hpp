/**
 * @file Ieet1b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the IEET1B exciter model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1bData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /// Internal variables of a `Ieet1b`.
      enum class Ieet1bInternalVariables : size_t
      {
        EFD,  ///< \f$E_\mathrm{fd}\f$ Field voltage
        VT,   ///< \f$V_T\f$ Filtered compounded terminal voltage
        VR,   ///< \f$VREAL\f$ Voltage-regulator output
        VREG, ///< \f$V_\mathrm{reg}\f$ Lagged voltage-regulator output
        XF,   ///< \f$x_F\f$ Rate feedback state
        EV,   ///< \f$e_V\f$ Limited voltage error
        VFE,  ///< \f$V_\mathrm{FE}\f$ Exciter field-current feedback
      };

      /// External variables of a `Ieet1b`.
      enum class Ieet1bExternalVariables : size_t
      {
        IR,   ///< \f$I_r\f$ Machine terminal current, real component on system base
        II,   ///< \f$I_i\f$ Machine terminal current, imaginary component on system base
        VREF, ///< \f$V_\mathrm{ref}\f$ Voltage-control reference
        BIAS, ///< \f$V_\mathrm{bias}\f$ Steady-state regulator input
        VS,   ///< \f$V_S\f$ Stabilizer input signal
        VREAL,
        VIMAG,
      };

      enum class Ieet1bCouplingTerms : size_t
      {
      };

      /**
       * @brief Modified IEEE type 1 excitation-system model with a limited voltage error.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Ieet1b : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Ieet1bData<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using BusPortsT    = BusPorts<ScalarT, IdxT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Ieet1b, Ieet1bData>;

        static constexpr auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        static constexpr auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        static constexpr auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        static constexpr auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        static constexpr auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);
        static constexpr auto EV   = static_cast<size_t>(Ieet1bInternalVariables::EV);
        static constexpr auto VFE  = static_cast<size_t>(Ieet1bInternalVariables::VFE);

        static constexpr auto IR    = static_cast<size_t>(Ieet1bExternalVariables::IR);
        static constexpr auto II    = static_cast<size_t>(Ieet1bExternalVariables::II);
        static constexpr auto VREF  = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        static constexpr auto BIAS  = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        static constexpr auto VS    = static_cast<size_t>(Ieet1bExternalVariables::VS);
        static constexpr auto VREAL = static_cast<size_t>(Ieet1bExternalVariables::VREAL);
        static constexpr auto VIMAG = static_cast<size_t>(Ieet1bExternalVariables::VIMAG);

      public:
        static constexpr const auto& manifest = IEET1B_MANIFEST;

        explicit Ieet1b(const ModelDataT& data);
        ~Ieet1b() override;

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
        RealT bias_{ZERO<RealT>};
        RealT vs_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT Tr_{ZERO<RealT>};
        RealT Vsmax_{static_cast<RealT>(0.2)};
        RealT Vsmin_{static_cast<RealT>(-0.2)};
        RealT Ka_{static_cast<RealT>(50.0)};
        RealT Ta1_{static_cast<RealT>(0.05)};
        RealT Vrmax_{ONE<RealT>};
        RealT Vrmin_{static_cast<RealT>(-1.0)};
        RealT Ta2_{static_cast<RealT>(0.02)};
        RealT KF1_{static_cast<RealT>(0.05)};
        RealT Tf1_{static_cast<RealT>(0.7)};
        RealT Ke_{static_cast<RealT>(0.1)};
        RealT Te_{static_cast<RealT>(0.5)};
        RealT E1_{static_cast<RealT>(2.8)};
        RealT SE1_{static_cast<RealT>(0.08)};
        RealT E2_{static_cast<RealT>(3.7)};
        RealT SE2_{static_cast<RealT>(0.33)};
        IdxT  Switch_{1};
        RealT Xe_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Keff_{ZERO<RealT>};
        RealT sw_on_{ZERO<RealT>};

        BusPortsT                 bus_ports_;
        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Isogov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the ISOGOV1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/ISOGOV1/Isogov1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Isogov1`.
      enum class Isogov1InternalVariables : size_t
      {
        XT,    ///< \f$x_\mathrm{T}\f$ Reheater lead-lag state (component base)
        VALVE, ///< \f$V\f$ Valve position (component base)
        XI,    ///< \f$x_\mathrm{I}\f$ Speed-control integrator (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Isogov1`.
      enum class Isogov1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PREF,  ///< \f$P^\mathrm{ref}\f$ Speed-load reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Isogov1CouplingTerms : size_t
      {
      };

      /**
       * @brief Isochronous steam turbine-governor model with proportional and integral speed control.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Isogov1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Isogov1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Isogov1, Isogov1Data>;

        static constexpr auto XT    = static_cast<size_t>(Isogov1InternalVariables::XT);
        static constexpr auto VALVE = static_cast<size_t>(Isogov1InternalVariables::VALVE);
        static constexpr auto XI    = static_cast<size_t>(Isogov1InternalVariables::XI);
        static constexpr auto PMECH = static_cast<size_t>(Isogov1InternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(Isogov1ExternalVariables::OMEGA);
        static constexpr auto PREF  = static_cast<size_t>(Isogov1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Isogov1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = ISOGOV1_MANIFEST;

        explicit Isogov1(const ModelDataT& data);
        ~Isogov1() override;

        int  allocate() override final;
        int  initialize() override final;
        int  tagDifferentiable() override final;
        int  setIndices() override final;
        void gather() override final;
        int  evaluateResidual() override final;
        int  evaluateJacobian() override final;

        Model::ConfigurationChecks verify() const override final;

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

        RealT pmech_{ZERO<RealT>};
        RealT speed_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT R_{static_cast<RealT>(0.05)};
        RealT Ki_{ONE<RealT>};
        RealT T1_{static_cast<RealT>(0.5)};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
        RealT T2_{static_cast<RealT>(2.1)};
        RealT T3_{static_cast<RealT>(7.0)};
        RealT Dt_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

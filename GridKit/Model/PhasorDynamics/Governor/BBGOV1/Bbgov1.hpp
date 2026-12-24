/**
 * @file Bbgov1.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the BBGOV1 governor model.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/BBGOV1/Bbgov1Data.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /// Internal variables of a `Bbgov1`.
      enum class Bbgov1InternalVariables : size_t
      {
        XG,    ///< \f$x_G\f$ Setpoint integrator (component base)
        PMEAS, ///< \f$P^\mathrm{meas}\f$ Filtered power feedback (component base)
        XI,    ///< \f$x_\mathrm{I}\f$ Power controller integrator (component base)
        XD,    ///< \f$x_D\f$ Valve demand (component base)
        P4,    ///< \f$P_4\f$ Turbine inlet power (component base)
        P5,    ///< \f$P_5\f$ Reheater power (component base)
        P6,    ///< \f$P_6\f$ Second stage power (component base)
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power (system base)
      };

      /// External variables of a `Bbgov1`.
      enum class Bbgov1ExternalVariables : size_t
      {
        OMEGA, ///< \f$\omega\f$ Machine speed deviation
        PELEC, ///< \f$P_\mathrm{e}\f$ Machine electrical power on system base
        PREF,  ///< \f$P^\mathrm{ref}\f$ Active-power reference on system base
        PAUX,  ///< \f$P^\mathrm{aux}\f$ Auxiliary power input on system base
      };

      enum class Bbgov1CouplingTerms : size_t
      {
      };

      /**
       * @brief European steam turbine-governor model with a rate-limited setpoint and a power controller.
       *
       * @tparam scalar_type Plain real or differentiable scalar type.
       * @tparam index_type Integer index type.
       */
      template <typename scalar_type, typename index_type>
      class Bbgov1 : public Component<scalar_type, index_type>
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
        using ModelDataT   = typename Bbgov1Data<RealT, IdxT>::View;
        using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
        using MonitorT     = Model::VariableMonitor<Bbgov1, Bbgov1Data>;

        static constexpr auto XG    = static_cast<size_t>(Bbgov1InternalVariables::XG);
        static constexpr auto PMEAS = static_cast<size_t>(Bbgov1InternalVariables::PMEAS);
        static constexpr auto XI    = static_cast<size_t>(Bbgov1InternalVariables::XI);
        static constexpr auto XD    = static_cast<size_t>(Bbgov1InternalVariables::XD);
        static constexpr auto P4    = static_cast<size_t>(Bbgov1InternalVariables::P4);
        static constexpr auto P5    = static_cast<size_t>(Bbgov1InternalVariables::P5);
        static constexpr auto P6    = static_cast<size_t>(Bbgov1InternalVariables::P6);
        static constexpr auto PMECH = static_cast<size_t>(Bbgov1InternalVariables::PMECH);

        static constexpr auto OMEGA = static_cast<size_t>(Bbgov1ExternalVariables::OMEGA);
        static constexpr auto PELEC = static_cast<size_t>(Bbgov1ExternalVariables::PELEC);
        static constexpr auto PREF  = static_cast<size_t>(Bbgov1ExternalVariables::PREF);
        static constexpr auto PAUX  = static_cast<size_t>(Bbgov1ExternalVariables::PAUX);

      public:
        static constexpr const auto& manifest = BBGOV1_MANIFEST;

        explicit Bbgov1(const ModelDataT& data);
        ~Bbgov1() override;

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
        RealT pelec_{ZERO<RealT>};
        RealT pref_{ZERO<RealT>};
        RealT paux_{ZERO<RealT>};
        RealT mva_{static_cast<RealT>(100.0)};
        RealT fcut_{ZERO<RealT>};
        RealT Ks_{static_cast<RealT>(20.0)};
        RealT Kls_{static_cast<RealT>(0.1)};
        RealT Kg_{static_cast<RealT>(0.02)};
        RealT Kp_{ONE<RealT>};
        RealT Tn_{static_cast<RealT>(10.0)};
        RealT Kd_{ONE<RealT>};
        RealT Td_{static_cast<RealT>(0.1)};
        RealT T4_{static_cast<RealT>(0.3)};
        RealT K2_{static_cast<RealT>(0.7)};
        RealT T5_{static_cast<RealT>(8.0)};
        RealT K3_{static_cast<RealT>(0.4)};
        RealT T6_{static_cast<RealT>(0.5)};
        RealT T1_{static_cast<RealT>(0.1)};
        IdxT  Switch_{0};
        RealT Pmax_{ONE<RealT>};
        RealT Pmin_{ZERO<RealT>};

        /// Derived from the parameters and the initial operating point
        RealT inlet_on_{ZERO<RealT>};

        SignalPortsT              ports_;
        std::unique_ptr<MonitorT> monitor_;
      };
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

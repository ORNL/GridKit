/**
 * @file Ieeet1.hpp
 * @brief Declaration of an optimal power flow IEEE Type 1 exciter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Exciter
    {
      /// Internal variables of an `Ieeet1`
      enum class Ieeet1InternalVariables : size_t
      {
        VREG, ///< \f$V_R\f$ Voltage regulator [p.u.]
        KE,   ///< \f$K_E^{\mathrm{eff}}\f$ Effective field resistance slope margin [p.u.]
        KSAT, ///< \f$k_\mathrm{sat}\f$ Scaled-quadratic saturation contribution [p.u.]
        VREF, ///< \f$V_\mathrm{ref}\f$ Reference terminal voltage [p.u.]
      };

      /// External variables of an `Ieeet1`, the voltage of its bus, then the field voltage of its machine
      enum class Ieeet1ExternalVariables : size_t
      {
        VR,  ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI,  ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
        EFD, ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      };

      /// Internal constraints of an `Ieeet1`, its steady-state equations
      enum class Ieeet1InternalConstraints : size_t
      {
        REGULATOR,  ///< Regulator output that the voltage error gives [p.u.]
        EXCITER,    ///< Regulator output that the field voltage requires [p.u.]
        SATURATION, ///< Saturation contribution of the field voltage [p.u.]
      };

      /**
       * @brief IEEE Type 1 exciter at steady state: the regulator output and
       * reference that the field voltage of its machine requires
       */
      template <typename scalar_type, typename index_type>
      class Ieeet1 final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Exciter::Ieeet1Data<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;

        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = Ieeet1InternalVariables;
        using ExternalVariablesT   = Ieeet1ExternalVariables;
        using InternalConstraintsT = Ieeet1InternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Exciter::Ieeet1Buses::bus,
                                          PhasorDynamics::Exciter::Ieeet1SignalOutputs::efd};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{BusT::NUM_SHARED_VARIABLES, NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0, 0};

        explicit Ieeet1(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Voltage regulator [p.u.]
        const ScalarT& Vr() const
        {
          return x_.getData()[static_cast<size_t>(Ieeet1InternalVariables::VREG)];
        }

        /// Reference terminal voltage [p.u.]
        const ScalarT& Vref() const
        {
          return x_.getData()[static_cast<size_t>(Ieeet1InternalVariables::VREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Regulator output as a fraction of `Vrmax` when `Ke` is zero
        static constexpr RealT AUTOMATIC_VR{0.1};

        RealT Ka_{50.0};
        RealT Ke_{-0.06};
        RealT Vrmin_{-1.0};
        RealT Vrmax_{1.0};
        RealT E1_{2.8};
        RealT E2_{3.73};
        RealT Se1_{0.04};
        RealT Se2_{0.33};

        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
      };
    } // namespace Exciter
  } // namespace OptimalPowerFlow
} // namespace GridKit

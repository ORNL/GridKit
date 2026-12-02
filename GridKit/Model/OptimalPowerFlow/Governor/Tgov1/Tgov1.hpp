/**
 * @file Tgov1.hpp
 * @brief Declaration of an optimal power flow steam turbine-governor.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1Data.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      /// Internal variables of a `Tgov1`, on its own base
      enum class Tgov1InternalVariables : size_t
      {
        PV,   ///< \f$P_\mathrm{v}\f$ Valve position [p.u.]
        PREF, ///< \f$P_\mathrm{ref}\f$ Governor reference [p.u.]
      };

      /// External variables of a `Tgov1`, the mechanical power of its machine
      enum class Tgov1ExternalVariables : size_t
      {
        PM, ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      };

      /// Internal constraints of a `Tgov1`, its steady-state equations
      enum class Tgov1InternalConstraints : size_t
      {
        VALVE,   ///< Valve position that the reference requires [p.u.]
        TURBINE, ///< Mechanical power that the valve position gives [p.u.]
      };

      /**
       * @brief Steam turbine-governor at steady state: the valve position and
       * reference that the mechanical power of its machine requires
       */
      template <typename scalar_type, typename index_type>
      class Tgov1 final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>;

        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = Tgov1InternalVariables;
        using ExternalVariablesT   = Tgov1ExternalVariables;
        using InternalConstraintsT = Tgov1InternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Governor::Tgov1SignalOutputs::pmech};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
            NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0};

        explicit Tgov1(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Valve position [p.u.]
        const ScalarT& Pv() const
        {
          return x_.getData()[static_cast<size_t>(Tgov1InternalVariables::PV)];
        }

        /// Governor reference [p.u.]
        const ScalarT& Pref() const
        {
          return x_.getData()[static_cast<size_t>(Tgov1InternalVariables::PREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        RealT Trate_{100.0};
        RealT R_{0.05};
        RealT Pvmax_{ONE<RealT>};
        RealT Pvmin_{ZERO<RealT>};
      };
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit

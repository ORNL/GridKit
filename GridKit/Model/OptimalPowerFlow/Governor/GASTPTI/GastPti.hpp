/**
 * @file GastPti.hpp
 * @brief Declaration of an optimal power flow gas turbine-governor.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      /// Internal variables of a `GastPti`, on its own base
      enum class GastPtiInternalVariables : size_t
      {
        XF,   ///< \f$x_F\f$ Fuel flow [p.u.]
        PREF, ///< \f$P^\mathrm{ref}\f$ Governor reference [p.u.]
      };

      /// External variables of a `GastPti`, the mechanical power of its machine
      enum class GastPtiExternalVariables : size_t
      {
        PM, ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      };

      /// Internal constraints of a `GastPti`, its steady-state equations
      enum class GastPtiInternalConstraints : size_t
      {
        VALVE,   ///< Fuel flow that the reference requires [p.u.]
        TURBINE, ///< Mechanical power that the fuel flow gives [p.u.]
      };

      /**
       * @brief Gas turbine-governor at steady state: the fuel flow and
       * reference that the mechanical power of its machine requires
       */
      template <typename scalar_type, typename index_type>
      class GastPti final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Governor::GastPtiData<RealT, IdxT>;

        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = GastPtiInternalVariables;
        using ExternalVariablesT   = GastPtiExternalVariables;
        using InternalConstraintsT = GastPtiInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Governor::GastPtiSignalOutputs::pmech};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
            NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0};

        explicit GastPti(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Fuel flow [p.u.]
        const ScalarT& Xf() const
        {
          return x_.getData()[static_cast<size_t>(GastPtiInternalVariables::XF)];
        }

        /// Governor reference [p.u.]
        const ScalarT& Pref() const
        {
          return x_.getData()[static_cast<size_t>(GastPtiInternalVariables::PREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        RealT Trate_{100.0};
        RealT At_{ONE<RealT>};
        RealT Vmax_{ONE<RealT>};
        RealT Vmin_{ZERO<RealT>};
      };
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit

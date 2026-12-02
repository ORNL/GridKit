/**
 * @file Hygov.hpp
 * @brief Declaration of an optimal power flow hydro turbine-governor.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace Governor
    {
      /// Internal variables of a `Hygov`, on its own base
      enum class HygovInternalVariables : size_t
      {
        G,    ///< \f$g\f$ Gate position [p.u.]
        PGV,  ///< \f$P_{\mathrm{GV}}\f$ Gate-to-power curve output [p.u.]
        PREF, ///< \f$P^\mathrm{ref}\f$ Governor reference [p.u.]
      };

      /// External variables of a `Hygov`, the mechanical power of its machine
      enum class HygovExternalVariables : size_t
      {
        PM, ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
      };

      /// Internal constraints of a `Hygov`, its steady-state equations
      enum class HygovInternalConstraints : size_t
      {
        GATE,    ///< Gate position that the reference requires [p.u.]
        CURVE,   ///< Curve output of the gate position [p.u.]
        TURBINE, ///< Mechanical power that the gate position gives [p.u.]
      };

      /**
       * @brief Hydro turbine-governor at steady state: the gate position and
       * reference that the mechanical power of its machine requires
       */
      template <typename scalar_type, typename index_type>
      class Hygov final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = PhasorDynamics::Governor::HygovData<RealT, IdxT>;

        using ComponentT::tag_;
        using ComponentT::x_;
        using ComponentT::x_lower_;
        using ComponentT::x_upper_;

      public:
        using InternalVariablesT   = HygovInternalVariables;
        using ExternalVariablesT   = HygovExternalVariables;
        using InternalConstraintsT = HygovInternalConstraints;
        using ExternalConstraintsT = Utilities::EmptyEnum;

        /// PhasorDynamics ports it connects, in port order
        static constexpr std::tuple PORTS{PhasorDynamics::Governor::HygovSignalOutputs::pmech};

        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
            NUM_SIGNAL_VARIABLES<IdxT>};
        static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{0};

        explicit Hygov(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        tagInequality() override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] void internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        /// Gate position [p.u.]
        const ScalarT& G() const
        {
          return x_.getData()[static_cast<size_t>(HygovInternalVariables::G)];
        }

        /// Governor reference [p.u.]
        const ScalarT& Pref() const
        {
          return x_.getData()[static_cast<size_t>(HygovInternalVariables::PREF)];
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        [[gnu::always_inline]] ScalarT gatePower(ScalarT gate) const;

        /// Points of the gate-to-power curve
        static constexpr size_t NUM_CURVE_POINTS{6};

        /// Gate and power points of the curve when none is given
        static constexpr std::array<RealT, NUM_CURVE_POINTS> IDENTITY_CURVE{0.0, 0.2, 0.4, 0.6, 0.8, 1.0};

        RealT Trate_{100.0};
        RealT Rperm_{0.04};
        RealT Gmax_{ONE<RealT>};
        RealT Gmin_{ZERO<RealT>};
        RealT At_{1.2};
        RealT Qnl_{0.05};
        RealT Hdam_{ONE<RealT>};

        std::array<RealT, NUM_CURVE_POINTS> Gv_{};
        std::array<RealT, NUM_CURVE_POINTS> Pgv_{};
      };
    } // namespace Governor
  } // namespace OptimalPowerFlow
} // namespace GridKit

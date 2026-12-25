/**
 * @file Genrou.hpp
 * @brief Declaration of the steady state of a round-rotor machine.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/Signal/Signal.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      /// Internal variables of a `Genrou`
      enum class GenrouInternalVariables : size_t
      {
        P,    ///< \f$P\f$ Active power on the system base [p.u.]
        Q,    ///< \f$Q\f$ Reactive power on the system base [p.u.]
        KSAT, ///< \f$k_\mathrm{sat}\f$ Saturation [-]
      };

      /// External variables of a `Genrou`, the voltage of its bus
      enum class GenrouExternalVariables : size_t
      {
        VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
        VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
      };

      /// Internal constraints of a `Genrou`
      enum class GenrouInternalConstraints : size_t
      {
        SATURATION, ///< Saturation of the sub-transient flux [-]
      };

      /// External constraint contributions of a `Genrou`, the power into its bus and its signals
      enum class GenrouExternalConstraints : size_t
      {
        DP,    ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
        DQ,    ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
        PMECH, ///< \f$P_\mathrm{m}\f$ Mechanical power on the system base [p.u.]
        EFD,   ///< \f$E_\mathrm{fd}\f$ Field voltage [p.u.]
      };

      /// Steady state of the PhasorDynamics `Genrou`
      template <typename scalar_type, typename index_type>
      class Genrou final : public Component<scalar_type, index_type>
      {
        using ComponentT = Component<scalar_type, index_type>;
        using ScalarT    = scalar_type;
        using IdxT       = index_type;
        using RealT      = typename ComponentT::RealT;
        using ModelDataT = GenrouData<RealT, IdxT>;
        using BusT       = Bus<scalar_type, index_type>;
        using SignalT    = Signal<scalar_type, index_type>;

      public:
        using InternalVariablesT   = GenrouInternalVariables;
        using ExternalVariablesT   = GenrouExternalVariables;
        using InternalConstraintsT = GenrouInternalConstraints;
        using ExternalConstraintsT = GenrouExternalConstraints;

        static constexpr IdxT NUM_PORTS = Utilities::enum_size<GenrouPorts>() + Utilities::enum_size<GenrouSignals>();

        /// The machine is at rest, so it adds nothing to `speed`
        static constexpr std::array<IdxT, NUM_PORTS> NUM_PORT_VARIABLES{
            BusT::NUM_SHARED_VARIABLES,
            0,
            0,
            0};
        static constexpr std::array<IdxT, NUM_PORTS> NUM_PORT_CONSTRAINTS{
            BusT::NUM_SHARED_CONSTRAINTS,
            SignalT::NUM_SHARED_CONSTRAINTS,
            SignalT::NUM_SHARED_CONSTRAINTS,
            0};

        explicit Genrou(const ModelDataT& data);

        Model::ConfigurationChecks verify() const override;
        int                        initialize() override;

        int evaluateGradient() override;
        int evaluateJacobian() override;
        int evaluateHessian(RealT sigma) override;

        [[gnu::always_inline]] ScalarT objective(const ScalarT* x, const ScalarT* external) const override;
        [[gnu::always_inline]] void    internalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;
        [[gnu::always_inline]] void    externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

        SignalT* getSignal(GenrouSignals port) const
        {
          const auto index = Utilities::enum_size<GenrouPorts>() + static_cast<IdxT>(port);
          return dynamic_cast<SignalT*>(this->ports().at(index).component);
        }

        /// Active power into the bus after evaluateConstraints() [p.u.]
        const ScalarT& P() const
        {
          return this->externalConstraint(static_cast<IdxT>(GenrouExternalConstraints::DP));
        }

        /// Reactive power into the bus after evaluateConstraints() [p.u.]
        const ScalarT& Q() const
        {
          return this->externalConstraint(static_cast<IdxT>(GenrouExternalConstraints::DQ));
        }

      private:
        void initializeParameters(const ModelDataT& data);
        void setDerivedParameters();

        /// Flux of the `S12` saturation factor [p.u.]
        static constexpr RealT S12_FLUX{1.2};

        RealT Ra_{0.0};
        RealT Xd_{2.1};
        RealT Xdpp_{0.18};
        RealT Xq_{0.5};
        RealT Xqpp_{0.18};
        RealT Xl_{0.15};
        RealT S10_{0.0};
        RealT S12_{0.0};
        bool  in_service_{true};

        RealT SA_{ZERO<RealT>};
        RealT SB_{ZERO<RealT>};
        RealT Xqd_{ZERO<RealT>};
        RealT u_{ONE<RealT>}; ///< Service status as a factor
      };
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit

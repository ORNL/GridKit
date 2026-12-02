/**
 * @file LoadZ.hpp
 * @brief Declaration of an optimal power flow constant-impedance load.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZ/LoadZData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// External variables of a `LoadZ`, the voltage of its bus
    enum class LoadZExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// External constraint contributions of a `LoadZ`, the power into its bus
    enum class LoadZExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /// Constant impedance to ground, with power positive into the bus
    template <typename scalar_type, typename index_type>
    class LoadZ final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = PhasorDynamics::LoadZData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

    public:
      using InternalVariablesT   = Utilities::EmptyEnum;
      using ExternalVariablesT   = LoadZExternalVariables;
      using InternalConstraintsT = Utilities::EmptyEnum;
      using ExternalConstraintsT = LoadZExternalConstraints;

      /// PhasorDynamics ports it connects, in port order
      static constexpr std::tuple PORTS{PhasorDynamics::LoadZBuses::bus};

      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
          BusT::NUM_SHARED_CONSTRAINTS};

      explicit LoadZ(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;

      int evaluateGradient() override;
      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] void externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      RealT R_{ONE<RealT>};
      RealT X_{ZERO<RealT>};
      bool  in_service_{true};

      RealT G_{ZERO<RealT>}; ///< Conductance to ground [p.u.]
      RealT B_{ZERO<RealT>}; ///< Susceptance to ground [p.u.]
      RealT u_{ONE<RealT>};  ///< Service status as a factor
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit

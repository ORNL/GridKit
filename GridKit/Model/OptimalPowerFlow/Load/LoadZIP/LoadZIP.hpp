/**
 * @file LoadZIP.hpp
 * @brief Declaration of an optimal power flow ZIP load.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>
#include <GridKit/Model/PhasorDynamics/Load/LoadZIP/LoadZIPData.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// External variables of a `LoadZIP`, the voltage of its bus
    enum class LoadZIPExternalVariables : size_t
    {
      VR, ///< \f$V_\mathrm{r}\f$ Real voltage [p.u.]
      VI, ///< \f$V_\mathrm{i}\f$ Imaginary voltage [p.u.]
    };

    /// External constraint contributions of a `LoadZIP`, the power into its bus
    enum class LoadZIPExternalConstraints : size_t
    {
      DP, ///< \f$\Delta P^\mathrm{bus}\f$ Active power into the bus [p.u.]
      DQ, ///< \f$\Delta Q^\mathrm{bus}\f$ Reactive power into the bus [p.u.]
    };

    /**
     * @brief ZIP load at steady state: the constant power of its state
     * current at the state voltage of its bus
     */
    template <typename scalar_type, typename index_type>
    class LoadZIP final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using ModelDataT = PhasorDynamics::LoadZIPData<RealT, IdxT>;
      using BusT       = Bus<scalar_type, index_type>;

    public:
      using InternalVariablesT   = Utilities::EmptyEnum;
      using ExternalVariablesT   = LoadZIPExternalVariables;
      using InternalConstraintsT = Utilities::EmptyEnum;
      using ExternalConstraintsT = LoadZIPExternalConstraints;

      /// PhasorDynamics ports it connects, in port order
      static constexpr std::tuple PORTS{PhasorDynamics::LoadZIPBuses::bus};

      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_VARIABLES{
          BusT::NUM_SHARED_VARIABLES};
      static constexpr std::array<IdxT, std::tuple_size_v<decltype(PORTS)>> NUM_PORT_CONSTRAINTS{
          BusT::NUM_SHARED_CONSTRAINTS};

      explicit LoadZIP(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;

      /// Set the bus voltage of the state, at which the state current is the demand
      void setStateVoltage(RealT Vr, RealT Vi);

      [[gnu::always_inline]] void externalConstraints(const ScalarT* x, const ScalarT* external, ScalarT* g) const override;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();

      RealT ir_{ZERO<RealT>};
      RealT ii_{ZERO<RealT>};
      bool  in_service_{true};

      RealT Vr_{ONE<RealT>};  ///< Real bus voltage of the state [p.u.]
      RealT Vi_{ZERO<RealT>}; ///< Imaginary bus voltage of the state [p.u.]
      RealT P_{ZERO<RealT>};  ///< Active demand [p.u.]
      RealT Q_{ZERO<RealT>};  ///< Reactive demand [p.u.]
      RealT u_{ONE<RealT>};   ///< Service status as a factor
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit

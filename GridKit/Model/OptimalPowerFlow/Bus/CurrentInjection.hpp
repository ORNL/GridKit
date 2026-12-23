/**
 * @file CurrentInjection.hpp
 * @brief Power injected into an OPF bus by a device terminal.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string>

#include <GridKit/Model/OptimalPowerFlow/Bus/Bus.hpp>
#include <GridKit/Model/OptimalPowerFlow/Component.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// Port 0 reads the bus voltage and adds to its power balance. Port 1
    /// reads the device current, positive into the bus on the system base.
    template <typename scalar_type, typename index_type>
    class CurrentInjection final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using BusT       = Bus<ScalarT, IdxT>;

    public:
      using InternalVariablesT   = Utilities::EmptyEnum;
      using InternalConstraintsT = Utilities::EmptyEnum;

      enum class ExternalVariablesT : size_t
      {
        VR,
        VI,
        IR,
        II
      };

      enum class ExternalConstraintsT : size_t
      {
        DP,
        DQ
      };

      static constexpr std::array<IdxT, 2> NUM_PORT_VARIABLES{BusT::NUM_SHARED_VARIABLES, 2};
      static constexpr std::array<IdxT, 2> NUM_PORT_CONSTRAINTS{BusT::NUM_SHARED_CONSTRAINTS, 0};

      explicit CurrentInjection(std::string id);

      Model::ConfigurationChecks verify() const override
      {
        return {};
      }

      int evaluateJacobian() override;
      int evaluateHessian(RealT sigma) override;

      [[gnu::always_inline]] void externalConstraints(const ScalarT*, const ScalarT* w, ScalarT* g) const override
      {
        const auto vr = w[0];
        const auto vi = w[1];
        const auto ir = w[2];
        const auto ii = w[3];

        g[0] = vr * ir + vi * ii;
        g[1] = vi * ir - vr * ii;
      }
    };
  } // namespace OptimalPowerFlow
} // namespace GridKit

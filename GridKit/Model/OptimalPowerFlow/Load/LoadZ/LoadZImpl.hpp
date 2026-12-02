/**
 * @file LoadZImpl.hpp
 * @brief Definition of an optimal power flow constant-impedance load.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/LoadZ/LoadZ.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : ComponentT(std::type_identity<LoadZ>{}, data.disambiguation_string)
    {
      initializeParameters(data);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadZ");
      checks.check(R_ * R_ + X_ * X_ > ZERO<RealT>, "R and X cannot both be zero");
      return checks;
    }

    /// Power into the bus, the negative of the demand
    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    LoadZ<scalar_type, index_type>::externalConstraints([[maybe_unused]] const ScalarT* x,
                                                        const ScalarT*                  external,
                                                        ScalarT*                        g) const
    {
      const auto VR = static_cast<size_t>(LoadZExternalVariables::VR);
      const auto VI = static_cast<size_t>(LoadZExternalVariables::VI);
      const auto DP = static_cast<size_t>(LoadZExternalConstraints::DP);
      const auto DQ = static_cast<size_t>(LoadZExternalConstraints::DQ);

      const ScalarT v2 = external[VR] * external[VR] + external[VI] * external[VI];

      g[DP] = -u_ * G_ * v2;
      g[DQ] = u_ * B_ * v2;
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = PhasorDynamics::LoadZParameters;
      using InitialValue = PhasorDynamics::LoadZInitialValues;

      const Model::ParameterReader    parameters(data, "LoadZ");
      const Model::InitialValueReader initial_values(data, "LoadZ");

      R_          = parameters.readReal(Params::R).value_or(R_);
      X_          = parameters.readReal(Params::X).value_or(X_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
      setDerivedParameters();
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setDerivedParameters()
    {
      u_ = ZERO<RealT>;
      if (in_service_)
      {
        u_ = ONE<RealT>;
      }

      const RealT denom = R_ * R_ + X_ * X_;

      G_ = R_ / denom;
      B_ = -X_ / denom;
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit

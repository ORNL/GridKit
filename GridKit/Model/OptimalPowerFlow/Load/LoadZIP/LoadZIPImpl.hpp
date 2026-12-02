/**
 * @file LoadZIPImpl.hpp
 * @brief Definition of an optimal power flow ZIP load.
 */

#pragma once

#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/Load/LoadZIP/LoadZIP.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    LoadZIP<scalar_type, index_type>::LoadZIP(const ModelDataT& data)
      : ComponentT(std::type_identity<LoadZIP>{}, data.disambiguation_string)
    {
      initializeParameters(data);
    }

    /// Every demand is valid
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZIP<scalar_type, index_type>::verify() const
    {
      return Model::ConfigurationChecks("LoadZIP");
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setStateVoltage(RealT Vr, RealT Vi)
    {
      Vr_ = Vr;
      Vi_ = Vi;
      setDerivedParameters();
    }

    /// Power into the bus, the negative of the demand
    template <typename scalar_type, typename index_type>
    [[gnu::always_inline]] void
    LoadZIP<scalar_type, index_type>::externalConstraints([[maybe_unused]] const ScalarT* x,
                                                          [[maybe_unused]] const ScalarT* external,
                                                          ScalarT*                        g) const
    {
      const auto DP = static_cast<size_t>(LoadZIPExternalConstraints::DP);
      const auto DQ = static_cast<size_t>(LoadZIPExternalConstraints::DQ);

      g[DP] = -u_ * P_;
      g[DQ] = -u_ * Q_;
    }

    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using InitialValue = PhasorDynamics::LoadZIPInitialValues;

      const Model::InitialValueReader initial_values(data, "LoadZIP");

      ir_         = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_         = initial_values.readReal(InitialValue::ii).value_or(ii_);
      in_service_ = initial_values.readBool(InitialValue::in_service).value_or(in_service_);
      setDerivedParameters();
    }

    /// Power of the state current at the state voltage
    template <typename scalar_type, typename index_type>
    void LoadZIP<scalar_type, index_type>::setDerivedParameters()
    {
      u_ = ZERO<RealT>;
      if (in_service_)
      {
        u_ = ONE<RealT>;
      }

      P_ = -(Vr_ * ir_ + Vi_ * ii_);
      Q_ = -(Vi_ * ir_ - Vr_ * ii_);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit

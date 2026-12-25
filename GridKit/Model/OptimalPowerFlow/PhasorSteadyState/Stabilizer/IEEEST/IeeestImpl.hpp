/**
 * @file IeeestImpl.hpp
 * @brief Definition of the steady state of Ieeest.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorSteadyState/Stabilizer/IEEEST/Ieeest.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorSteadyState
    {
      template <typename scalar_type, typename index_type>
      Ieeest<scalar_type, index_type>::Ieeest(const ModelDataT& data)
        : ComponentT(std::type_identity<Ieeest>{}, data.id)
      {
        using Params = IeeestParameters;
        const Model::ParameterReader reader(data, "Ieeest");

        T6_    = reader.readReal(Params::T6).value_or(T6_);
        Ks_    = reader.readReal(Params::Ks).value_or(Ks_);
        Lsmin_ = reader.readReal(Params::Lsmin).value_or(Lsmin_);
        Lsmax_ = reader.readReal(Params::Lsmax).value_or(Lsmax_);
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeest<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeest");
        checks.check(Lsmin_ <= Lsmax_, "Lsmin must not exceed Lsmax");
        return checks;
      }

      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Ieeest<scalar_type, index_type>::internalConstraints(const ScalarT* x,
                                                           const ScalarT* external,
                                                           ScalarT*       g) const
      {
        const auto OUTPUT     = static_cast<size_t>(IeeestInternalVariables::OUTPUT);
        const auto INPUT      = static_cast<size_t>(IeeestExternalVariables::INPUT);
        const auto STABILIZER = static_cast<size_t>(IeeestInternalConstraints::STABILIZER);

        // The washout passes a constant input only when bypassed.
        const ScalarT v7 = static_cast<RealT>(T6_ == ZERO<RealT>) * Ks_ * external[INPUT];
        g[STABILIZER]    = -x[OUTPUT] + Math::clamp(v7, Lsmin_, Lsmax_);
      }

    } // namespace PhasorSteadyState
  } // namespace OptimalPowerFlow
} // namespace GridKit

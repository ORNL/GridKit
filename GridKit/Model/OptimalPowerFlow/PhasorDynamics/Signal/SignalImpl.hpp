/**
 * @file SignalImpl.hpp
 * @brief Definition of a signal of the steady state of a PhasorDynamics case.
 */

#pragma once

#include <type_traits>

#include <GridKit/Model/OptimalPowerFlow/ComponentImpl.hpp>
#include <GridKit/Model/OptimalPowerFlow/PhasorDynamics/Signal/Signal.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      template <typename scalar_type, typename index_type>
      Signal<scalar_type, index_type>::Signal(const ModelDataT& data)
        : ComponentT(std::type_identity<Signal>{}, data.id)
      {
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Signal<scalar_type, index_type>::verify() const
      {
        return Model::ConfigurationChecks("Signal");
      }

      /// The value leaves the balance, to which the connected models add
      template <typename scalar_type, typename index_type>
      [[gnu::always_inline]] void
      Signal<scalar_type, index_type>::internalConstraints(const ScalarT*                  x,
                                                           [[maybe_unused]] const ScalarT* external,
                                                           ScalarT*                        g) const
      {
        const auto VALUE   = static_cast<size_t>(SignalInternalVariables::VALUE);
        const auto BALANCE = static_cast<size_t>(SignalInternalConstraints::BALANCE);

        g[BALANCE] = -x[VALUE];
      }
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit

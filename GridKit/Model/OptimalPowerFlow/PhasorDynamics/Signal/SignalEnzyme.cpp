/**
 * @file SignalEnzyme.cpp
 * @brief Steady-state Signal instantiation for Enzyme.
 */

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "SignalImpl.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    namespace PhasorDynamics
    {
      template <typename scalar_type, typename index_type>
      int Signal<scalar_type, index_type>::evaluateJacobian()
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template class Signal<double, size_t>;
    } // namespace PhasorDynamics
  } // namespace OptimalPowerFlow
} // namespace GridKit

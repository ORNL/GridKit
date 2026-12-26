/**
 * @file SignalObjectiveEnzyme.cpp
 * @brief Enzyme derivatives of the signal objective.
 */

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "SignalObjectiveImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateHessian()
    {
      return ComponentT::evaluateHessian(*this);
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateIntegrandJacobian()
    {
      return ComponentT::evaluateIntegrandJacobian(*this);
    }

    // Available template instantiations
    template class SignalObjective<double, long int>;
    template class SignalObjective<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit

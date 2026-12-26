/**
 * @file SignalObjective.cpp
 * @brief Signal objective without Enzyme.
 */

#include "SignalObjectiveImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int SignalObjective<scalar_type, index_type>::evaluateIntegrandJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class SignalObjective<double, long int>;
    template class SignalObjective<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit

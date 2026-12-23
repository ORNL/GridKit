/**
 * @file Wt3e1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WT3E1 electrical-control model.
 */

#include "Wt3e1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      /**
       * @brief Assemble the Jacobian from the dependency maps
       *
       * @note Currently only used for testing.
       */
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Wt3e1<DependencyTracking::Variable, long int>;
      template class Wt3e1<DependencyTracking::Variable, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

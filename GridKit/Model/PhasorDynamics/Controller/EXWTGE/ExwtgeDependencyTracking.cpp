/**
 * @file ExwtgeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXWTGE electrical control model.
 */

#include "ExwtgeImpl.hpp"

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
      int Exwtge<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Exwtge<DependencyTracking::Variable, long int>;
      template class Exwtge<DependencyTracking::Variable, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Gast2aDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GAST2A governor model.
 */

#include "Gast2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      /**
       * @brief Assemble the Jacobian from the dependency maps
       *
       * @note Currently only used for testing.
       */
      template <typename scalar_type, typename index_type>
      int Gast2a<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Gast2a<DependencyTracking::Variable, long int>;
      template class Gast2a<DependencyTracking::Variable, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

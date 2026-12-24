/**
 * @file BpaejDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAEJ exciter model.
 */

#include "BpaejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      /**
       * @brief Assemble the Jacobian from the dependency maps
       *
       * @note Currently only used for testing.
       */
      template <typename scalar_type, typename index_type>
      int Bpaej<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Bpaej<DependencyTracking::Variable, long int>;
      template class Bpaej<DependencyTracking::Variable, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

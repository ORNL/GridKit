/**
 * @file EsurryDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the ESURRY exciter model.
 */

#include "EsurryImpl.hpp"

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
      int Esurry<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Esurry<DependencyTracking::Variable, long int>;
      template class Esurry<DependencyTracking::Variable, size_t>;
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Pf2DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PF2 power factor controller model.
 */

#include "Pf2Impl.hpp"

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
      int Pf2<scalar_type, index_type>::evaluateJacobian()
      {
        this->constructCsr();

        return 0;
      }

      template class Pf2<DependencyTracking::Variable, long int>;
      template class Pf2<DependencyTracking::Variable, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit

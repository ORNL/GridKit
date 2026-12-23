/**
 * @file GensaeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENSAE machine model.
 */

#include "GensaeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Assemble the Jacobian from the dependency maps
     *
     * @note Currently only used for testing.
     */
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::evaluateJacobian()
    {
      this->constructCsr();

      return 0;
    }

    template class Gensae<DependencyTracking::Variable, long int>;
    template class Gensae<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit

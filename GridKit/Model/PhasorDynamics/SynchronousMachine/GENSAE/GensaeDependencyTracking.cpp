/**
 * @file GensaeDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GENSAE machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GensaeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Gensae<DependencyTracking::Variable, long int>;
    template class Gensae<DependencyTracking::Variable, size_t>;

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Gensae, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

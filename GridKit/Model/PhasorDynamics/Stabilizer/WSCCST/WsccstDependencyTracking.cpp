/**
 * @file WsccstDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the WSCCST stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WsccstImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Wsccst<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Wsccst<DependencyTracking::Variable, long int>;
      template class Wsccst<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Wsccst, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

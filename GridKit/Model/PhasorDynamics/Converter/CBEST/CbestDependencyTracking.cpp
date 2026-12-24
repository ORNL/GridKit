/**
 * @file CbestDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the CBEST converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CbestImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Cbest<DependencyTracking::Variable, long int>;
      template class Cbest<DependencyTracking::Variable, size_t>;
    } // namespace Converter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Converter::Cbest, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

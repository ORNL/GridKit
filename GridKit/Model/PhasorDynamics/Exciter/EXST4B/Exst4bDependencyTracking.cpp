/**
 * @file Exst4bDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXST4B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exst4b<DependencyTracking::Variable, long int>;
      template class Exst4b<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exst4b, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

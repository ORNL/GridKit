/**
 * @file BpaekDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the BPAEK exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaekImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaek<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Bpaek<DependencyTracking::Variable, long int>;
      template class Bpaek<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Bpaek, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

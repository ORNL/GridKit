/**
 * @file Urst5tDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the URST5T exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Urst5tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Urst5t<DependencyTracking::Variable, long int>;
      template class Urst5t<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Urst5t, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

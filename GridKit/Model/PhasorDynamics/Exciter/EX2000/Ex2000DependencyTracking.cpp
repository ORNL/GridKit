/**
 * @file Ex2000DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EX2000 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ex2000Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ex2000<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ex2000<DependencyTracking::Variable, long int>;
      template class Ex2000<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Ex2000, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

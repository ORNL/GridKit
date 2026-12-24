/**
 * @file Exdc1DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXDC1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc1<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exdc1<DependencyTracking::Variable, long int>;
      template class Exdc1<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exdc1, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

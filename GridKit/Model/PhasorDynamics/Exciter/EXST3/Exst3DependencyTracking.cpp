/**
 * @file Exst3DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the EXST3 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Exst3<DependencyTracking::Variable, long int>;
      template class Exst3<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Exst3, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

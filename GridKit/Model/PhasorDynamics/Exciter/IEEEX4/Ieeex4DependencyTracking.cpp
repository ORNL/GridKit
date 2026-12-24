/**
 * @file Ieeex4DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the IEEEX4 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeex4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeex4<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ieeex4<DependencyTracking::Variable, long int>;
      template class Ieeex4<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Ieeex4, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

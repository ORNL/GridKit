/**
 * @file MexsDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the MEXS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MexsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Mexs<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Mexs<DependencyTracking::Variable, long int>;
      template class Mexs<DependencyTracking::Variable, size_t>;
    } // namespace Exciter

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Exciter::Mexs, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

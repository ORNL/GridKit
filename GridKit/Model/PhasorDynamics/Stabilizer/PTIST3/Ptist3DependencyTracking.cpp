/**
 * @file Ptist3DependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the PTIST3 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ptist3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ptist3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class Ptist3<DependencyTracking::Variable, long int>;
      template class Ptist3<DependencyTracking::Variable, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Stabilizer::Ptist3, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

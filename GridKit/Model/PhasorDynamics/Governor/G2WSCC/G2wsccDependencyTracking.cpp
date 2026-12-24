/**
 * @file G2wsccDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the G2WSCC governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "G2wsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int G2wscc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template class G2wscc<DependencyTracking::Variable, long int>;
      template class G2wscc<DependencyTracking::Variable, size_t>;
    } // namespace Governor

    template DeviceEntry<DependencyTracking::Variable, size_t> deviceEntry<Governor::G2wscc, DependencyTracking::Variable, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Wt4t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT4T power-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt4tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt4t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt4t<double, long int>;
      template class Wt4t<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wt4t, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

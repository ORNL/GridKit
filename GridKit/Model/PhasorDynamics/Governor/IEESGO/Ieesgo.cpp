/**
 * @file Ieesgo.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEESGO governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IeesgoImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ieesgo<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieesgo: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieesgo<double, long int>;
      template class Ieesgo<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ieesgo, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

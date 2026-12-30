/**
 * @file Repce.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCE controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repce<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repce: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repce<double, long int>;
      template class Repce<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Repce, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

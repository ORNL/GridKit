/**
 * @file Ccomp4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CCOMP4 controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ccomp4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Ccomp4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ccomp4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ccomp4<double, long int>;
      template class Ccomp4<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Ccomp4, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

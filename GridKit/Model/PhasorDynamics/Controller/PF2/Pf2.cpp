/**
 * @file Pf2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PF2 power factor controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pf2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pf2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pf2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pf2<double, long int>;
      template class Pf2<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Pf2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Repcgfmc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCGFMC1 plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Repcgfmc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcgfmc1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repcgfmc1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repcgfmc1<double, long int>;
      template class Repcgfmc1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Repcgfmc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Wt4e.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT4E electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt4eImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt4e<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt4e: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt4e<double, long int>;
      template class Wt4e<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt4e, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

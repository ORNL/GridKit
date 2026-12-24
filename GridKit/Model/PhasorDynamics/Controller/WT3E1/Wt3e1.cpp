/**
 * @file Wt3e1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT3E1 electrical-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt3e1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt3e1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt3e1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt3e1<double, long int>;
      template class Wt3e1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt3e1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

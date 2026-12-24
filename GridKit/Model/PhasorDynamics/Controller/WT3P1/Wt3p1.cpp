/**
 * @file Wt3p1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT3P1 pitch-control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt3p1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt3p1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt3p1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt3p1<double, long int>;
      template class Wt3p1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt3p1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

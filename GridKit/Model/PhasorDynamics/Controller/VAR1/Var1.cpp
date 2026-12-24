/**
 * @file Var1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VAR1 var controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Var1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Var1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Var1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Var1<double, long int>;
      template class Var1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Var1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

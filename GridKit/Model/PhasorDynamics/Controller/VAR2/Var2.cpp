/**
 * @file Var2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VAR2 var controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Var2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Var2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Var2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Var2<double, long int>;
      template class Var2<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Var2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

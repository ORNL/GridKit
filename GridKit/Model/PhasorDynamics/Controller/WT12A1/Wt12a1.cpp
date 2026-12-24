/**
 * @file Wt12a1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT12A1 aerodynamic model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt12a1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt12a1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt12a1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt12a1<double, long int>;
      template class Wt12a1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt12a1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

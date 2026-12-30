/**
 * @file Wtgibffra.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WTGIBFFRA controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WtgibffraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wtgibffra<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wtgibffra: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wtgibffra<double, long int>;
      template class Wtgibffra<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wtgibffra, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

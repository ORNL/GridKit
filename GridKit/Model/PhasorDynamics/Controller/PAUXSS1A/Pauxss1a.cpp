/**
 * @file Pauxss1a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PAUXSS1A auxiliary power controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pauxss1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pauxss1a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pauxss1a<double, long int>;
      template class Pauxss1a<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Pauxss1a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

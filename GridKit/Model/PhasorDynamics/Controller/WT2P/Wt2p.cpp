/**
 * @file Wt2p.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT2P aerodynamic model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt2pImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt2p<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt2p: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt2p<double, long int>;
      template class Wt2p<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt2p, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

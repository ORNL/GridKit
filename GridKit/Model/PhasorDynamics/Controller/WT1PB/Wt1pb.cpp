/**
 * @file Wt1pb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT1PB controller model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt1pbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Wt1pb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt1pb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt1pb<double, long int>;
      template class Wt1pb<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Wt1pb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

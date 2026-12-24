/**
 * @file Gastwd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GASTWD governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastwdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastwd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gastwd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gastwd<double, long int>;
      template class Gastwd<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Gastwd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

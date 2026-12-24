/**
 * @file Tgov1d.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TGOV1D governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov1dImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov1d<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tgov1d: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Tgov1d<double, long int>;
      template class Tgov1d<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Tgov1d, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

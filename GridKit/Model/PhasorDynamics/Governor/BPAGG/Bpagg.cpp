/**
 * @file Bpagg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGG governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaggImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagg<double, long int>;
      template class Bpagg<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Bpagg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

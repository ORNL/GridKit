/**
 * @file Wesgov.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WESGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WesgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wesgov<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wesgov: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wesgov<double, long int>;
      template class Wesgov<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wesgov, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

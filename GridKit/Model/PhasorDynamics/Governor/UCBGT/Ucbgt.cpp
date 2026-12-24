/**
 * @file Ucbgt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the UCBGT governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "UcbgtImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ucbgt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ucbgt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ucbgt<double, long int>;
      template class Ucbgt<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ucbgt, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

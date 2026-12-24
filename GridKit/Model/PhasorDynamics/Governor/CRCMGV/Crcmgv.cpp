/**
 * @file Crcmgv.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CRCMGV governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CrcmgvImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Crcmgv: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Crcmgv<double, long int>;
      template class Crcmgv<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Crcmgv, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

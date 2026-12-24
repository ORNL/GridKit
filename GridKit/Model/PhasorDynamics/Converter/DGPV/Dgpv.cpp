/**
 * @file Dgpv.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DGPV converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DgpvImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Dgpv: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Dgpv<double, long int>;
      template class Dgpv<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Dgpv, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

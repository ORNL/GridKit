/**
 * @file Pv1g.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PV1G converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pv1gImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Pv1g<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pv1g: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pv1g<double, long int>;
      template class Pv1g<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Pv1g, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

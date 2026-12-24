/**
 * @file Svcwsc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SVCWSC converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "SvcwscImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Svcwsc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Svcwsc<double, long int>;
      template class Svcwsc<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Svcwsc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

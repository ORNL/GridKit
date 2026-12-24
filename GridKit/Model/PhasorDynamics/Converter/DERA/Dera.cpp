/**
 * @file Dera.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DERA converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DeraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Dera<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Dera: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Dera<double, long int>;
      template class Dera<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Dera, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

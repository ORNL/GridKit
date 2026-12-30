/**
 * @file Svsmo2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SVSMO2 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Svsmo2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Svsmo2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Svsmo2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Svsmo2<double, long int>;
      template class Svsmo2<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Svsmo2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

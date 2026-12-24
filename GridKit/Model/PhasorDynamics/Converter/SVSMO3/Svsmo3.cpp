/**
 * @file Svsmo3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SVSMO3 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Svsmo3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Svsmo3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Svsmo3<double, long int>;
      template class Svsmo3<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Svsmo3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Cdc6.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CDC6 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cdc6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cdc6<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Cdc6: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Cdc6<double, long int>;
      template class Cdc6<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Cdc6, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Msc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MSC1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Msc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Msc1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Msc1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Msc1<double, long int>;
      template class Msc1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Msc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

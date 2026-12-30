/**
 * @file Vhvdca1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the VHVDCA1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Vhvdca1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Vhvdca1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Vhvdca1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Vhvdca1<double, long int>;
      template class Vhvdca1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Vhvdca1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

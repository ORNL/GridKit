/**
 * @file Regfma1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGFMA1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Regfma1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regfma1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regfma1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regfma1<double, long int>;
      template class Regfma1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Regfma1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

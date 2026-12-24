/**
 * @file Regfmc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGFMC1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Regfmc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regfmc1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regfmc1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regfmc1<double, long int>;
      template class Regfmc1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Regfmc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Regfmb1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGFMB1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Regfmb1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regfmb1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regfmb1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regfmb1<double, long int>;
      template class Regfmb1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Regfmb1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

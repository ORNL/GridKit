/**
 * @file Genind.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENIND induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenindImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Genind<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Genind: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Genind<double, long int>;
      template class Genind<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Genind, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

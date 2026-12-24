/**
 * @file Genwri.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENWRI induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenwriImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Genwri<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Genwri: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Genwri<double, long int>;
      template class Genwri<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Genwri, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

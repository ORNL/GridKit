/**
 * @file Regcb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REGCB converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RegcbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Regcb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Regcb<double, long int>;
      template class Regcb<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Regcb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

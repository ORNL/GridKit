/**
 * @file Wt4g.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT4G converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt4gImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt4g<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt4g: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt4g<double, long int>;
      template class Wt4g<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt4g, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Wt3g2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT3G2 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt3g2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt3g2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt3g2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt3g2<double, long int>;
      template class Wt3g2<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt3g2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

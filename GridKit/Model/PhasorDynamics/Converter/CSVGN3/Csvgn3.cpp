/**
 * @file Csvgn3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CSVGN3 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Csvgn3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Csvgn3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Csvgn3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Csvgn3<double, long int>;
      template class Csvgn3<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Csvgn3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

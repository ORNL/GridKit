/**
 * @file Csvgn6.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CSVGN6 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Csvgn6Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Csvgn6<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Csvgn6: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Csvgn6<double, long int>;
      template class Csvgn6<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Csvgn6, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

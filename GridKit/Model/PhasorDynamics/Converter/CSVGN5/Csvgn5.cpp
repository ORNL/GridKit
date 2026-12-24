/**
 * @file Csvgn5.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CSVGN5 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Csvgn5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Csvgn5<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Csvgn5: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Csvgn5<double, long int>;
      template class Csvgn5<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Csvgn5, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

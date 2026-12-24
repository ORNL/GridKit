/**
 * @file Csvgn1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CSVGN1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Csvgn1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Csvgn1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Csvgn1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Csvgn1<double, long int>;
      template class Csvgn1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Csvgn1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

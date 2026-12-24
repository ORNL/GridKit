/**
 * @file Wt4g1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT4G1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt4g1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt4g1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt4g1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt4g1<double, long int>;
      template class Wt4g1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt4g1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

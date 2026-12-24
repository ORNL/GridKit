/**
 * @file Perc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PERC1 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Perc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Perc1: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Perc1<double, long int>;
    template class Perc1<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Perc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Perc2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PERC2 load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Perc2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc2<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Perc2: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Perc2<double, long int>;
    template class Perc2<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Perc2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

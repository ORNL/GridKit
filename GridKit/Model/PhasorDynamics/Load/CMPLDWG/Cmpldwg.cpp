/**
 * @file Cmpldwg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CMPLDWG load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CmpldwgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Cmpldwg<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Cmpldwg: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Cmpldwg<double, long int>;
    template class Cmpldwg<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Cmpldwg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

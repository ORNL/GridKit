/**
 * @file Ieel.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEL load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IeelImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ieel<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Ieel: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Ieel<double, long int>;
    template class Ieel<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ieel, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Gentra.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENTRA machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentra<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gentra: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Gentra<double, long int>;
    template class Gentra<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentra, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

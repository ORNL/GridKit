/**
 * @file Genroe.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENROE machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenroeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genroe<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Genroe: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Genroe<double, long int>;
    template class Genroe<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Genroe, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

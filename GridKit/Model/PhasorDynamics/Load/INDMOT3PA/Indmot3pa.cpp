/**
 * @file Indmot3pa.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the INDMOT3PA load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot3paImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot3pa<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Indmot3pa: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Indmot3pa<double, long int>;
    template class Indmot3pa<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Indmot3pa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

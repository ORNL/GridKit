/**
 * @file Bpatypela.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPATYPELA load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpatypelaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpatypela<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Bpatypela: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Bpatypela<double, long int>;
    template class Bpatypela<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Bpatypela, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Gensal.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a GENSAL generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GensalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian evaluation not implemented yet
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gensal: Jacobian evaluation is not implemented\n";
      return 0;
    }

    // Available template instantiations
    template class Gensal<double, long int>;
    template class Gensal<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gensal, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

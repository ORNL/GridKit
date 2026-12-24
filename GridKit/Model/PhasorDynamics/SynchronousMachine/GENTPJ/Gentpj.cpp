/**
 * @file Gentpj.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENTPJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpjImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpj<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gentpj: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Gentpj<double, long int>;
    template class Gentpj<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentpj, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

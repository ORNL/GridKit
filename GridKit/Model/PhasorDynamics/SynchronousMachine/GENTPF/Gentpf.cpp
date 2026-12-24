/**
 * @file Gentpf.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENTPF machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentpfImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentpf<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gentpf: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Gentpf<double, long int>;
    template class Gentpf<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentpf, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

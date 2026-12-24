/**
 * @file Gensae.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GENSAE machine model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GensaeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gensae<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gensae: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Gensae<double, long int>;
    template class Gensae<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gensae, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Indmot1p.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the INDMOT1P load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot1pImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Indmot1p: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Indmot1p<double, long int>;
    template class Indmot1p<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Indmot1p, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

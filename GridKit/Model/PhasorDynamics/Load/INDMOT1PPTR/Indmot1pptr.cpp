/**
 * @file Indmot1pptr.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the INDMOT1PPTR load model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot1pptrImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot1pptr<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Indmot1pptr: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template class Indmot1pptr<double, long int>;
    template class Indmot1pptr<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Indmot1pptr, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

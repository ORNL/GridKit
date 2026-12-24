/**
 * @file Ieet1a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEET1A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieet1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieet1a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieet1a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieet1a<double, long int>;
      template class Ieet1a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieet1a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Ieet1b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEET1B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieet1bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieet1b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieet1b<double, long int>;
      template class Ieet1b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieet1b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

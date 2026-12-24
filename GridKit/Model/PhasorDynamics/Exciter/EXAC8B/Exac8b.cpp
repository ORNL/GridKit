/**
 * @file Exac8b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC8B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac8bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac8b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac8b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac8b<double, long int>;
      template class Exac8b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac8b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

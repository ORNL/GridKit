/**
 * @file Ac8b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC8B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac8bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac8b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac8b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac8b<double, long int>;
      template class Ac8b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac8b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

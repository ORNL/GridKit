/**
 * @file Ac7c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC7C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac7cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac7c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac7c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac7c<double, long int>;
      template class Ac7c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac7c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

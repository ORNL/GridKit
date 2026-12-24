/**
 * @file Ac4c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC4C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac4cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac4c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac4c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac4c<double, long int>;
      template class Ac4c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac4c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

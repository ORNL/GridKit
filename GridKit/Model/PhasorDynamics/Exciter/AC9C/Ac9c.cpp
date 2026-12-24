/**
 * @file Ac9c.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the AC9C exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ac9cImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ac9c<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ac9c: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ac9c<double, long int>;
      template class Ac9c<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ac9c, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

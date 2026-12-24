/**
 * @file Exac1m.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC1M exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac1mImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac1m<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac1m: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac1m<double, long int>;
      template class Exac1m<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac1m, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Exdc2ge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXDC2GE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc2geImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exdc2ge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exdc2ge<double, long int>;
      template class Exdc2ge<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exdc2ge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

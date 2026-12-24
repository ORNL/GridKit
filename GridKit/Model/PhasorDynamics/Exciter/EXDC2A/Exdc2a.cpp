/**
 * @file Exdc2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXDC2A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exdc2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exdc2a<double, long int>;
      template class Exdc2a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exdc2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Exdc4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXDC4 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exdc4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exdc4<double, long int>;
      template class Exdc4<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exdc4, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

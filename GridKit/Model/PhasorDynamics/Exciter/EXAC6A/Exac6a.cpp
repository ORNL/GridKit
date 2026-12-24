/**
 * @file Exac6a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC6A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac6aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac6a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac6a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac6a<double, long int>;
      template class Exac6a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac6a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

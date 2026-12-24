/**
 * @file Exac1a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC1A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac1a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac1a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac1a<double, long int>;
      template class Exac1a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac1a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

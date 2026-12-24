/**
 * @file Exst2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXST2A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exst2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exst2a<double, long int>;
      template class Exst2a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exst2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

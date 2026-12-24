/**
 * @file Esst2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST2A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst2a<double, long int>;
      template class Esst2a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esst2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

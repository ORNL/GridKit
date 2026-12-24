/**
 * @file Esdc2a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESDC2A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esdc2aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esdc2a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esdc2a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esdc2a<double, long int>;
      template class Esdc2a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esdc2a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Esdc3a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESDC3A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esdc3aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esdc3a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esdc3a<double, long int>;
      template class Esdc3a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esdc3a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

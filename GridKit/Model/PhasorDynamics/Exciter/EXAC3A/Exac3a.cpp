/**
 * @file Exac3a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC3A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac3aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac3a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac3a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac3a<double, long int>;
      template class Exac3a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac3a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

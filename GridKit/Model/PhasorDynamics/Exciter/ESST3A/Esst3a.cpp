/**
 * @file Esst3a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST3A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst3aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst3a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst3a<double, long int>;
      template class Esst3a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esst3a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

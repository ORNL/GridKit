/**
 * @file Exst1pti.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXST1PTI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst1ptiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst1pti<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exst1pti: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exst1pti<double, long int>;
      template class Exst1pti<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exst1pti, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

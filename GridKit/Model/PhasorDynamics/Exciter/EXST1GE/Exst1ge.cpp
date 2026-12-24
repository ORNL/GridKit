/**
 * @file Exst1ge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXST1GE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst1geImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst1ge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exst1ge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exst1ge<double, long int>;
      template class Exst1ge<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exst1ge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

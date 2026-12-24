/**
 * @file Ieeet5.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEET5 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeet5Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeet5<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeet5: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeet5<double, long int>;
      template class Ieeet5<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieeet5, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

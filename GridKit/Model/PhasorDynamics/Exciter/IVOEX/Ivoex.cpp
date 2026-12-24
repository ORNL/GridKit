/**
 * @file Ivoex.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IVOEX exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IvoexImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ivoex<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ivoex: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ivoex<double, long int>;
      template class Ivoex<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ivoex, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

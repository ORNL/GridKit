/**
 * @file Exbas.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXBAS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExbasImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exbas<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exbas: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exbas<double, long int>;
      template class Exbas<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exbas, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

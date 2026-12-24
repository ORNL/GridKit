/**
 * @file Bpafe.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafe<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafe: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafe<double, long int>;
      template class Bpafe<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafe, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

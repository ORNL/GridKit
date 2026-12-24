/**
 * @file Bpafj.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFJ exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafjImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafj<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafj: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafj<double, long int>;
      template class Bpafj<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafj, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

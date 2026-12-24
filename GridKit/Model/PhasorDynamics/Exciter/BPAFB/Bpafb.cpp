/**
 * @file Bpafb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFB exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafb<double, long int>;
      template class Bpafb<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

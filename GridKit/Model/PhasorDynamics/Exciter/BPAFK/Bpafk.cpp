/**
 * @file Bpafk.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFK exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafkImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafk<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafk: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafk<double, long int>;
      template class Bpafk<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafk, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Bpafg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFG exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafg<double, long int>;
      template class Bpafg<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Bpafh.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFH exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafhImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafh<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafh: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafh<double, long int>;
      template class Bpafh<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafh, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

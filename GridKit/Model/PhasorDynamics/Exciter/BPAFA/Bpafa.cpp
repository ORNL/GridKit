/**
 * @file Bpafa.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFA exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafa<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafa: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafa<double, long int>;
      template class Bpafa<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

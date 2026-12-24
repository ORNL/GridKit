/**
 * @file Bpaff.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFF exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaffImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaff<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaff: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaff<double, long int>;
      template class Bpaff<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaff, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

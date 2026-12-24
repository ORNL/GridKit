/**
 * @file Bpaej.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEJ exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaej<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaej: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaej<double, long int>;
      template class Bpaej<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaej, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

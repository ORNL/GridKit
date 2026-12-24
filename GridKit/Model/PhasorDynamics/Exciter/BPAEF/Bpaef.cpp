/**
 * @file Bpaef.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEF exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaefImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaef<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaef: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaef<double, long int>;
      template class Bpaef<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaef, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

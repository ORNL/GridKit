/**
 * @file Bpaec.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEC exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaec<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaec: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaec<double, long int>;
      template class Bpaec<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaec, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

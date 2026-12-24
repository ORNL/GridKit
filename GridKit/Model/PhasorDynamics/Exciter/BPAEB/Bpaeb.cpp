/**
 * @file Bpaeb.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEB exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaebImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaeb<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaeb: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaeb<double, long int>;
      template class Bpaeb<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaeb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

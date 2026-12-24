/**
 * @file Bpafd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFD exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpafdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafd<double, long int>;
      template class Bpafd<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

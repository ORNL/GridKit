/**
 * @file Exac3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC3 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac3<double, long int>;
      template class Exac3<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

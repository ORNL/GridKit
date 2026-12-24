/**
 * @file Exac1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXAC1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exac1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exac1<double, long int>;
      template class Exac1<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

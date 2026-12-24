/**
 * @file Esst6b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST6B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst6bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst6b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst6b<double, long int>;
      template class Esst6b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esst6b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

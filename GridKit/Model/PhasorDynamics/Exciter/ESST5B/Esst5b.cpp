/**
 * @file Esst5b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST5B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst5bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst5b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst5b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst5b<double, long int>;
      template class Esst5b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esst5b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

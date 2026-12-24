/**
 * @file Esst4b.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the ESST4B exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Esst4bImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Esst4b: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Esst4b<double, long int>;
      template class Esst4b<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Esst4b, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

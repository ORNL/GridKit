/**
 * @file Sexsge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the SEXSGE exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "SexsgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Sexsge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Sexsge<double, long int>;
      template class Sexsge<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Sexsge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Exdc1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXDC1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exdc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exdc1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exdc1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exdc1<double, long int>;
      template class Exdc1<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exdc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

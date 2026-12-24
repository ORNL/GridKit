/**
 * @file Expic1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXPIC1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Expic1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Expic1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Expic1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Expic1<double, long int>;
      template class Expic1<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Expic1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

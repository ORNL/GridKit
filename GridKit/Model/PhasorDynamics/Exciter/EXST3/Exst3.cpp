/**
 * @file Exst3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXST3 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exst3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exst3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exst3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exst3<double, long int>;
      template class Exst3<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exst3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

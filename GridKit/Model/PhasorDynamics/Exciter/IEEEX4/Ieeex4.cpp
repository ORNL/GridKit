/**
 * @file Ieeex4.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEEEX4 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieeex4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeex4<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieeex4: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieeex4<double, long int>;
      template class Ieeex4<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieeex4, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

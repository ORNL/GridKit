/**
 * @file Exeli.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXELI exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExeliImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exeli<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exeli: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exeli<double, long int>;
      template class Exeli<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exeli, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

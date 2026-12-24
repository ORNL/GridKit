/**
 * @file Bpaeg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEG exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaegImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaeg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaeg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaeg<double, long int>;
      template class Bpaeg<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaeg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

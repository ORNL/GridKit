/**
 * @file Bpafl.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAFL exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaflImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpafl<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpafl: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpafl<double, long int>;
      template class Bpafl<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpafl, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Urst5t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the URST5T exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Urst5tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Urst5t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Urst5t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Urst5t<double, long int>;
      template class Urst5t<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Urst5t, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

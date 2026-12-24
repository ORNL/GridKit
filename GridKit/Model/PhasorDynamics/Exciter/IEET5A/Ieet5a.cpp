/**
 * @file Ieet5a.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IEET5A exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ieet5aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieet5a<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ieet5a: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ieet5a<double, long int>;
      template class Ieet5a<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Ieet5a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

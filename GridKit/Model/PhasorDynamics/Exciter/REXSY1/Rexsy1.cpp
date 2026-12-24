/**
 * @file Rexsy1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REXSY1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Rexsy1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Rexsy1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Rexsy1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Rexsy1<double, long int>;
      template class Rexsy1<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Rexsy1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

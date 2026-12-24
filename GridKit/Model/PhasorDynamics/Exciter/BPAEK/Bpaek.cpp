/**
 * @file Bpaek.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAEK exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpaekImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bpaek<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpaek: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpaek<double, long int>;
      template class Bpaek<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bpaek, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

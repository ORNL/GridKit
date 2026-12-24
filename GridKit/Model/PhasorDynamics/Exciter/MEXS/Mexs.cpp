/**
 * @file Mexs.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MEXS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MexsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Mexs<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Mexs: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Mexs<double, long int>;
      template class Mexs<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Mexs, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

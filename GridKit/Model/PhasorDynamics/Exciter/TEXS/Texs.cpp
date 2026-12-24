/**
 * @file Texs.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TEXS exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TexsImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Texs: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Texs<double, long int>;
      template class Texs<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Texs, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

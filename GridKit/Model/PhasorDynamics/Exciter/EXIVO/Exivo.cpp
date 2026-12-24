/**
 * @file Exivo.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXIVO exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExivoImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exivo<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exivo: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exivo<double, long int>;
      template class Exivo<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exivo, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

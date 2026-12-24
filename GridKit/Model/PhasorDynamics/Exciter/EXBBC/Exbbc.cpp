/**
 * @file Exbbc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the EXBBC exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ExbbcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exbbc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Exbbc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Exbbc<double, long int>;
      template class Exbbc<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exbbc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

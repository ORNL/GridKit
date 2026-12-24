/**
 * @file Bbsex1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BBSEX1 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Bbsex1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Bbsex1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bbsex1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bbsex1<double, long int>;
      template class Bbsex1<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Bbsex1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Maxex1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MAXEX1 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Maxex1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Maxex1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Maxex1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Maxex1<double, long int>;
      template class Maxex1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Maxex1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

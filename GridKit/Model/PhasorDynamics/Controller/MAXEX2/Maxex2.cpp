/**
 * @file Maxex2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MAXEX2 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Maxex2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Maxex2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Maxex2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Maxex2<double, long int>;
      template class Maxex2<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Maxex2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

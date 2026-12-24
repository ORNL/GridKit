/**
 * @file Basoel2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BASOEL2 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Basoel2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Basoel2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Basoel2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Basoel2<double, long int>;
      template class Basoel2<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Basoel2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

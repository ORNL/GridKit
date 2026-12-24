/**
 * @file Mnlex1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the MNLEX1 limiter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Mnlex1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Mnlex1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Mnlex1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Mnlex1<double, long int>;
      template class Mnlex1<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Mnlex1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

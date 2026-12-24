/**
 * @file Repcd.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCD plant control model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "RepcdImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repcd<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repcd: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Repcd<double, long int>;
      template class Repcd<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Repcd, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

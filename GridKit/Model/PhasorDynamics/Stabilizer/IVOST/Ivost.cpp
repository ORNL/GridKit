/**
 * @file Ivost.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the IVOST stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "IvostImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ivost<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ivost: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ivost<double, long int>;
      template class Ivost<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Ivost, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Pfqrg.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PFQRG regulator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PfqrgImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Pfqrg<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pfqrg: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pfqrg<double, long int>;
      template class Pfqrg<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Pfqrg, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

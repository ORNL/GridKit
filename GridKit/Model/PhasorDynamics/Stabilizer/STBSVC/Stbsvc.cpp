/**
 * @file Stbsvc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the STBSVC stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "StbsvcImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Stbsvc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Stbsvc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Stbsvc<double, long int>;
      template class Stbsvc<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Stbsvc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

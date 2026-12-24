/**
 * @file Ptist1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PTIST1 stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ptist1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ptist1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ptist1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ptist1<double, long int>;
      template class Ptist1<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Ptist1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

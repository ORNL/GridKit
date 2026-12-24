/**
 * @file Wsieg1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WSIEG1 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wsieg1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wsieg1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wsieg1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wsieg1<double, long int>;
      template class Wsieg1<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wsieg1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

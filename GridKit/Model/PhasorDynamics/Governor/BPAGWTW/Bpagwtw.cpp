/**
 * @file Bpagwtw.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the BPAGWTW governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpagwtwImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Bpagwtw<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Bpagwtw: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Bpagwtw<double, long int>;
      template class Bpagwtw<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Bpagwtw, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

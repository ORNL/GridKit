/**
 * @file Pvd1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the PVD1 converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pvd1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Pvd1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Pvd1<double, long int>;
      template class Pvd1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Pvd1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

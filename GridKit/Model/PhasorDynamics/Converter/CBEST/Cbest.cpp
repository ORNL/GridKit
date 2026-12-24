/**
 * @file Cbest.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CBEST converter model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "CbestImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Cbest: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Cbest<double, long int>;
      template class Cbest<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Cbest, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Cimtr3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIMTR3 induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cimtr3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cimtr3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Cimtr3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Cimtr3<double, long int>;
      template class Cimtr3<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Cimtr3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

/**
 * @file Cimtr1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the CIMTR1 induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Cimtr1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Cimtr1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Cimtr1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Cimtr1<double, long int>;
      template class Cimtr1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Cimtr1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

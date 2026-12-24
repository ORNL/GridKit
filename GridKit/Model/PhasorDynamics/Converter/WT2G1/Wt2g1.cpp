/**
 * @file Wt2g1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT2G1 induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt2g1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt2g1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt2g1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt2g1<double, long int>;
      template class Wt2g1<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt2g1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

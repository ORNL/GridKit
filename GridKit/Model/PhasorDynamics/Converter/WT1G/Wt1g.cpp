/**
 * @file Wt1g.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT1G induction generator model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt1gImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Wt1g<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt1g: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt1g<double, long int>;
      template class Wt1g<double, size_t>;
    } // namespace Converter

    template DeviceEntry<double, size_t> deviceEntry<Converter::Wt1g, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

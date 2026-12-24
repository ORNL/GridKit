/**
 * @file Turczt.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the TURCZT governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "TurcztImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Turczt: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Turczt<double, long int>;
      template class Turczt<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Turczt, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit

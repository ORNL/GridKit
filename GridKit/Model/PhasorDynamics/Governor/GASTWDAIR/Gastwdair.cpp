/**
 * @file Gastwdair.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GASTWDAIR governor model.
 */

#include "GastwdairImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gastwdair: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gastwdair<double, long int>;
      template class Gastwdair<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

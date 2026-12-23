/**
 * @file Wpidhy.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WPIDHY governor model.
 */

#include "WpidhyImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wpidhy: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wpidhy<double, long int>;
      template class Wpidhy<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit

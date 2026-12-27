/**
 * @file Switch.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT switch instantiation with dependency-tracking derivatives.
 */

#include "SwitchImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the switch.
     *
     * The partials depend on `open`, so they are evaluated at every call.
     */
    template <typename scalar_type, typename index_type>
    int Switch<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluatePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Switch<double, size_t>;
  } // namespace EMT
} // namespace GridKit

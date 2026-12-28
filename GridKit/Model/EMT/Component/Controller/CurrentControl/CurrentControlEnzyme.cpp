/**
 * @file CurrentControlEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT converter current control instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "CurrentControlImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the converter current control.
    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class CurrentControl<double, size_t>;
  } // namespace EMT
} // namespace GridKit

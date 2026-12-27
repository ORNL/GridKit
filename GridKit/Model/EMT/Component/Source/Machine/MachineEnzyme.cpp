/**
 * @file MachineEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT synchronous machine instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "MachineImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the synchronous machine.
    template <typename scalar_type, typename index_type>
    int Machine<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Machine<double, size_t>;
  } // namespace EMT
} // namespace GridKit

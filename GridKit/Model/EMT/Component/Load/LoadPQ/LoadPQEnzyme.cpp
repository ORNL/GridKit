/**
 * @file LoadPQEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT constant-power load instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "LoadPQImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the constant-power load.
    template <typename scalar_type, typename index_type>
    int LoadPQ<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class LoadPQ<double, size_t>;
  } // namespace EMT
} // namespace GridKit

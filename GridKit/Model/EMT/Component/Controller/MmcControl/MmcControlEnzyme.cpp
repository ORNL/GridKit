/**
 * @file MmcControlEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT power control with frequency and voltage support instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "MmcControlImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the power control with frequency and voltage support.
    template <typename scalar_type, typename index_type>
    int MmcControl<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class MmcControl<double, size_t>;
  } // namespace EMT
} // namespace GridKit

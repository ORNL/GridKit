/**
 * @file DcLinkControlEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT DC-link voltage and reactive-power control instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "DcLinkControlImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the DC-link voltage and reactive-power control.
    template <typename scalar_type, typename index_type>
    int DcLinkControl<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class DcLinkControl<double, size_t>;
  } // namespace EMT
} // namespace GridKit

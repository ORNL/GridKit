/**
 * @file DcPowerControlEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT DC-DC converter power control instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "DcPowerControlImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the DC-DC converter power control.
    template <typename scalar_type, typename index_type>
    int DcPowerControl<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class DcPowerControl<double, size_t>;
  } // namespace EMT
} // namespace GridKit

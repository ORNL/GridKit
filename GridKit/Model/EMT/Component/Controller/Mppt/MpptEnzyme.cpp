/**
 * @file MpptEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT maximum power point tracking instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "MpptImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the maximum power point tracking.
    template <typename scalar_type, typename index_type>
    int Mppt<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Mppt<double, size_t>;
  } // namespace EMT
} // namespace GridKit

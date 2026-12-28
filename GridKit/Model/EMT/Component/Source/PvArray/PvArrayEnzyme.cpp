/**
 * @file PvArrayEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT photovoltaic array instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "PvArrayImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the photovoltaic array.
    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class PvArray<double, size_t>;
  } // namespace EMT
} // namespace GridKit

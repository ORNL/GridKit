/**
 * @file Esst1aEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT ESST1A exciter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Esst1aImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the ESST1A exciter.
    template <typename scalar_type, typename index_type>
    int Esst1a<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Esst1a<double, size_t>;
  } // namespace EMT
} // namespace GridKit

/**
 * @file Exst1PtiEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT EXST1-PTI exciter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Exst1PtiImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the EXST1-PTI exciter.
    template <typename scalar_type, typename index_type>
    int Exst1Pti<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Exst1Pti<double, size_t>;
  } // namespace EMT
} // namespace GridKit

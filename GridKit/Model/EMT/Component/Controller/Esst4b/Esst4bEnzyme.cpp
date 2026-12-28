/**
 * @file Esst4bEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT ESST4B exciter instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Esst4bImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the ESST4B exciter.
    template <typename scalar_type, typename index_type>
    int Esst4b<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Esst4b<double, size_t>;
  } // namespace EMT
} // namespace GridKit

/**
 * @file TransformerEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transformer instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "TransformerImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the transformer.
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Transformer<double, size_t>;
  } // namespace EMT
} // namespace GridKit

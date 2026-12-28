/**
 * @file Ggov1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT GGOV1 turbine governor instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "Ggov1Impl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /// Evaluate the Jacobian entries of the GGOV1 turbine governor.
    template <typename scalar_type, typename index_type>
    int Ggov1<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Ggov1<double, size_t>;
  } // namespace EMT
} // namespace GridKit

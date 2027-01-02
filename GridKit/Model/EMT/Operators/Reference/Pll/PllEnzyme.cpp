/**
 * @file PllEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT phase-locked loop instantiation with Enzyme derivatives.
 */

#include <GridKit/Model/EMT/ComponentEnzyme.hpp>

#include "PllImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Recompute the partials of the phase-locked loop at the current state.
     * @return 0 on success or the status of the failed evaluation.
     */
    template <typename scalar_type, typename index_type>
    int Pll<scalar_type, index_type>::evaluateJacobian()
    {
      if (const int status = this->evaluateEnzymePartials(*this))
      {
        return status;
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class Pll<double, size_t>;
  } // namespace EMT
} // namespace GridKit

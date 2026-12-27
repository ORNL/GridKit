/**
 * @file LoadRLC.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT parallel RLC load instantiation with dependency-tracking derivatives.
 */

#include "LoadRLCImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the load.
     *
     * The load is linear, so its partials are evaluated once.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::evaluateJacobian()
    {
      if (this->nnz() == 0)
      {
        if (const int status = this->evaluatePartials(*this))
        {
          return status;
        }
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class LoadRLC<double, size_t>;
  } // namespace EMT
} // namespace GridKit

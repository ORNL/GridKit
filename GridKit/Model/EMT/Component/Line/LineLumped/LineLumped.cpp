/**
 * @file LineLumped.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT lumped line instantiation with dependency-tracking derivatives.
 */

#include "LineLumpedImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Evaluate the Jacobian entries of the line.
     *
     * The line is linear, so its partials are evaluated once per binding.
     * @return 0 on success or the status of the failed evaluation.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::evaluateJacobian()
    {
      if (this->nnz() == 0)
      {
        const int status = this->evaluatePartials(*this);
        if (status != 0)
        {
          return status;
        }
      }
      return this->constructCoo();
    }

    // Available template instantiations
    template class LineLumped<double, size_t>;
  } // namespace EMT
} // namespace GridKit

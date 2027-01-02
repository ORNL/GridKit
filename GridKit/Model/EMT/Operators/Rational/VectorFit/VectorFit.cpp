/**
 * @file VectorFit.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT VectorFit operator instantiation.
 */

#include "VectorFitImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    // Available template instantiations
    template class VectorFit<double, size_t>;
  } // namespace EMT
} // namespace GridKit

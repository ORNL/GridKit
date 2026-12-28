/**
 * @file Delay.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT transport delay instantiation.
 */

#include "DelayImpl.hpp"

namespace GridKit
{
  namespace EMT
  {
    // Available template instantiations
    template class Delay<double, size_t>;
  } // namespace EMT
} // namespace GridKit

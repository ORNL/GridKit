/**
 * @file SignalNode.cpp
 * @brief Signal node model implementation.
 */
#include "SignalNode.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template class SignalNode<double, size_t>;
    template class SignalNode<double, long>;

  } // namespace PhasorDynamics
} // namespace GridKit

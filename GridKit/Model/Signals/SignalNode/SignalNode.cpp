/**
 * @file SignalNode model implementation.
 */
#include "SignalNode.hpp"

namespace GridKit
{
  namespace Signals
  {
    template class SignalNode<double, size_t>;
    template class SignalNode<double, long>;

  } // namespace Signals
} // namespace GridKit

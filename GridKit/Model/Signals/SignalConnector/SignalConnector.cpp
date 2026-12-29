/**
 * @file SignalConnector model implementation.
 */
#include "SignalConnector.hpp"

namespace GridKit
{
  namespace Signals
  {
    template class SignalConnector<double, size_t>;
    template class SignalConnector<double, long>;

  } // namespace Signals
} // namespace GridKit

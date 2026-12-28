/**
 * @file SignalTypes.hpp
 * @brief Makes signal types from the Signals library available in PhasorDynamics.
 */

#pragma once

#include <GridKit/Model/Signals/SignalIn.hpp>
#include <GridKit/Model/Signals/SignalNode/SignalNode.hpp>
#include <GridKit/Model/Signals/SignalNode/SignalNodeData.hpp>
#include <GridKit/Model/Signals/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/Signals/SignalOut.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Signals::SignalIn;
    using Signals::SignalNode;
    using Signals::SignalNodeData;
    using Signals::SignalNodeSet;
    using Signals::SignalOut;
    using Signals::SignalPorts;
  } // namespace PhasorDynamics
} // namespace GridKit

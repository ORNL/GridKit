/**
 * @file SignalTypes.hpp
 * @brief Makes signal types from the Signals library available in PhasorDynamics.
 */

#pragma once

#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnectorSet.hpp>
#include <GridKit/Model/Signals/SignalInlet.hpp>
#include <GridKit/Model/Signals/SignalOutlet.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Signals::SignalConnector;
    using Signals::SignalConnectorData;
    using Signals::SignalConnectorSet;
    using Signals::SignalInlet;
    using Signals::SignalOutlet;
    using Signals::SignalPorts;
  } // namespace PhasorDynamics
} // namespace GridKit

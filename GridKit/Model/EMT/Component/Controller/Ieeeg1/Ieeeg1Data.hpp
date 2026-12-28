/**
 * @file Ieeeg1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT IEEEG1 turbine governor.
 */

#pragma once

#include <GridKit/Model/Controller/Ieeeg1/Ieeeg1Data.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Ieeeg1`
    template <typename real_type, typename index_type>
    using Ieeeg1Data =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Ieeeg1Parameters,
                      Model::Controller::Ieeeg1Buses,
                      Model::Controller::Ieeeg1SignalInputs,
                      Model::Controller::Ieeeg1SignalOutputs,
                      Model::Controller::Ieeeg1MonitorableVariables,
                      Model::Controller::Ieeeg1InitialValues>;
  } // namespace EMT
} // namespace GridKit

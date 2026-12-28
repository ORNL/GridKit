/**
 * @file Ieeet1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT IEEET1 exciter.
 */

#pragma once

#include <GridKit/Model/Controller/Ieeet1/Ieeet1Data.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Ieeet1`
    template <typename real_type, typename index_type>
    using Ieeet1Data =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Ieeet1Parameters,
                      Model::Controller::Ieeet1Buses,
                      Model::Controller::Ieeet1SignalInputs,
                      Model::Controller::Ieeet1SignalOutputs,
                      Model::Controller::Ieeet1MonitorableVariables,
                      Model::Controller::Ieeet1InitialValues>;
  } // namespace EMT
} // namespace GridKit

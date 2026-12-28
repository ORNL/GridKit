/**
 * @file Tgov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT TGOV1 turbine governor.
 */

#pragma once

#include <GridKit/Model/Controller/Tgov1/Tgov1Data.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Tgov1`
    template <typename real_type, typename index_type>
    using Tgov1Data =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Tgov1Parameters,
                      Model::Controller::Tgov1Buses,
                      Model::Controller::Tgov1SignalInputs,
                      Model::Controller::Tgov1SignalOutputs,
                      Model::Controller::Tgov1MonitorableVariables,
                      Model::Controller::Tgov1InitialValues>;
  } // namespace EMT
} // namespace GridKit

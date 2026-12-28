/**
 * @file Ggov1Data.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT GGOV1 turbine governor.
 */

#pragma once

#include <GridKit/Model/Controller/Ggov1/Ggov1Data.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Ggov1`
    template <typename real_type, typename index_type>
    using Ggov1Data =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Ggov1Parameters,
                      Model::Controller::Ggov1Buses,
                      Model::Controller::Ggov1SignalInputs,
                      Model::Controller::Ggov1SignalOutputs,
                      Model::Controller::Ggov1MonitorableVariables,
                      Model::Controller::Ggov1InitialValues>;
  } // namespace EMT
} // namespace GridKit

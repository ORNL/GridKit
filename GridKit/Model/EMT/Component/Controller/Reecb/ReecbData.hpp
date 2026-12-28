/**
 * @file ReecbData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT REECB electrical controller.
 */

#pragma once

#include <GridKit/Model/Controller/Reecb/ReecbData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Reecb`
    template <typename real_type, typename index_type>
    using ReecbData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::ReecbParameters,
                      Model::Controller::ReecbBuses,
                      Model::Controller::ReecbSignalInputs,
                      Model::Controller::ReecbSignalOutputs,
                      Model::Controller::ReecbMonitorableVariables,
                      Model::Controller::ReecbInitialValues>;
  } // namespace EMT
} // namespace GridKit

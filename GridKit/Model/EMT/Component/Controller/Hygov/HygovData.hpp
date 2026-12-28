/**
 * @file HygovData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT HYGOV turbine governor.
 */

#pragma once

#include <GridKit/Model/Controller/Hygov/HygovData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Hygov`
    template <typename real_type, typename index_type>
    using HygovData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::HygovParameters,
                      Model::Controller::HygovBuses,
                      Model::Controller::HygovSignalInputs,
                      Model::Controller::HygovSignalOutputs,
                      Model::Controller::HygovMonitorableVariables,
                      Model::Controller::HygovInitialValues>;
  } // namespace EMT
} // namespace GridKit

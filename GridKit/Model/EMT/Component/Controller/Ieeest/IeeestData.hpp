/**
 * @file IeeestData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT IEEEST stabilizer.
 */

#pragma once

#include <GridKit/Model/Controller/Ieeest/IeeestData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Ieeest`
    template <typename real_type, typename index_type>
    using IeeestData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::IeeestParameters,
                      Model::Controller::IeeestBuses,
                      Model::Controller::IeeestSignalInputs,
                      Model::Controller::IeeestSignalOutputs,
                      Model::Controller::IeeestMonitorableVariables,
                      Model::Controller::IeeestInitialValues>;
  } // namespace EMT
} // namespace GridKit

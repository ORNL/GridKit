/**
 * @file ReecaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT REECA electrical controller.
 */

#pragma once

#include <GridKit/Model/Controller/Reeca/ReecaData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Reeca`
    template <typename real_type, typename index_type>
    using ReecaData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::ReecaParameters,
                      Model::Controller::ReecaBuses,
                      Model::Controller::ReecaSignalInputs,
                      Model::Controller::ReecaSignalOutputs,
                      Model::Controller::ReecaMonitorableVariables,
                      Model::Controller::ReecaInitialValues>;
  } // namespace EMT
} // namespace GridKit

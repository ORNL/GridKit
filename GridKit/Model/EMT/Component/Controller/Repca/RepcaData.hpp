/**
 * @file RepcaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT REPCA plant controller.
 */

#pragma once

#include <GridKit/Model/Controller/Repca/RepcaData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `Repca`
    template <typename real_type, typename index_type>
    using RepcaData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::RepcaParameters,
                      Model::Controller::RepcaBuses,
                      Model::Controller::RepcaSignalInputs,
                      Model::Controller::RepcaSignalOutputs,
                      Model::Controller::RepcaMonitorableVariables,
                      Model::Controller::RepcaInitialValues>;
  } // namespace EMT
} // namespace GridKit

/**
 * @file Esdc1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT ESDC1A exciter.
 */

#pragma once

#include <GridKit/Model/Controller/Esdc1a/Esdc1aData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Esdc1a`
    template <typename real_type, typename index_type>
    using Esdc1aData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Esdc1aParameters,
                      Model::Controller::Esdc1aBuses,
                      Model::Controller::Esdc1aSignalInputs,
                      Model::Controller::Esdc1aSignalOutputs,
                      Model::Controller::Esdc1aMonitorableVariables,
                      Model::Controller::Esdc1aInitialValues>;
  } // namespace EMT
} // namespace GridKit

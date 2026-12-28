/**
 * @file Esst1aData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT ESST1A exciter.
 */

#pragma once

#include <GridKit/Model/Controller/Esst1a/Esst1aData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Esst1a`
    template <typename real_type, typename index_type>
    using Esst1aData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Esst1aParameters,
                      Model::Controller::Esst1aBuses,
                      Model::Controller::Esst1aSignalInputs,
                      Model::Controller::Esst1aSignalOutputs,
                      Model::Controller::Esst1aMonitorableVariables,
                      Model::Controller::Esst1aInitialValues>;
  } // namespace EMT
} // namespace GridKit

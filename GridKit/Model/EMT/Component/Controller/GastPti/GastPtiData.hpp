/**
 * @file GastPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT GASTPTI turbine governor.
 */

#pragma once

#include <GridKit/Model/Controller/GastPti/GastPtiData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `GastPti`
    template <typename real_type, typename index_type>
    using GastPtiData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::GastPtiParameters,
                      Model::Controller::GastPtiBuses,
                      Model::Controller::GastPtiSignalInputs,
                      Model::Controller::GastPtiSignalOutputs,
                      Model::Controller::GastPtiMonitorableVariables,
                      Model::Controller::GastPtiInitialValues>;
  } // namespace EMT
} // namespace GridKit

/**
 * @file Esst4bData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT ESST4B exciter.
 */

#pragma once

#include <GridKit/Model/Controller/Esst4b/Esst4bData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Esst4b`
    template <typename real_type, typename index_type>
    using Esst4bData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Esst4bParameters,
                      Model::Controller::Esst4bBuses,
                      Model::Controller::Esst4bSignalInputs,
                      Model::Controller::Esst4bSignalOutputs,
                      Model::Controller::Esst4bMonitorableVariables,
                      Model::Controller::Esst4bInitialValues>;
  } // namespace EMT
} // namespace GridKit

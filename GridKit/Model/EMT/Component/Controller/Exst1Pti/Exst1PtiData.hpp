/**
 * @file Exst1PtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT EXST1-PTI exciter.
 */

#pragma once

#include <GridKit/Model/Controller/Exst1Pti/Exst1PtiData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for an `Exst1Pti`
    template <typename real_type, typename index_type>
    using Exst1PtiData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::Exst1PtiParameters,
                      Model::Controller::Exst1PtiBuses,
                      Model::Controller::Exst1PtiSignalInputs,
                      Model::Controller::Exst1PtiSignalOutputs,
                      Model::Controller::Exst1PtiMonitorableVariables,
                      Model::Controller::Exst1PtiInitialValues>;
  } // namespace EMT
} // namespace GridKit

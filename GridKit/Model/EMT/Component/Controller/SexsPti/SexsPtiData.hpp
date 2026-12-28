/**
 * @file SexsPtiData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the EMT SEXS-PTI exciter.
 */

#pragma once

#include <GridKit/Model/Controller/SexsPti/SexsPtiData.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Contains modeling data for a `SexsPti`
    template <typename real_type, typename index_type>
    using SexsPtiData =
        ComponentData<real_type,
                      index_type,
                      Model::Controller::SexsPtiParameters,
                      Model::Controller::SexsPtiBuses,
                      Model::Controller::SexsPtiSignalInputs,
                      Model::Controller::SexsPtiSignalOutputs,
                      Model::Controller::SexsPtiMonitorableVariables,
                      Model::Controller::SexsPtiInitialValues>;
  } // namespace EMT
} // namespace GridKit

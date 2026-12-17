/**
 * @file LineDistributedData.hpp
 * @brief Data of an EMT distributed line.
 */

#pragma once

#include <GridKit/Model/EMT/Operators/Shift/Propagation/PropagationData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class LineDistributedBuses : size_t
    {
      bus1,
      bus2,
    };

    enum class LineDistributedParameters : size_t
    {
      N,
      K,
      conductors,
      Yc,
      H,
    };

    enum class LineDistributedInternalVariables : size_t
    {
      i_ref1,
      i_ref2,
    };

    enum class LineDistributedInitialValues : size_t
    {
      i_ref1,
      i_ref2,
    };

    /// Connections to the pole states and incident signals, fixed by the model
    enum class LineDistributedInputs : size_t
    {
      yc1,
      yc2,
      h21,
      h12,
    };

    enum class LineDistributedOutputs : size_t
    {
      i_c1,
      i_c2,
      i_inc1,
      i_inc2,
    };

    template <typename RealT, typename IdxT>
    struct LineDistributedData
    {
      using InitialValues = LineDistributedInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = LineDistributedParameters;

      IdxT                         N{0};
      IdxT                         K{0};
      std::vector<IdxT>            conductors;
      VectorFitData<RealT, IdxT>   Yc;
      PropagationData<RealT, IdxT> H;

      static constexpr std::tuple PARAMETERS{
          Parameter{Parameters::N, &LineDistributedData::N},
          Parameter{Parameters::K, &LineDistributedData::K},
          Parameter{Parameters::conductors, &LineDistributedData::conductors},
          Parameter{Parameters::Yc, &LineDistributedData::Yc},
          Parameter{Parameters::H, &LineDistributedData::H}};
    };

    using LineDistributedManifest = ComponentManifest<
        LineDistributedParameters,
        LineDistributedBuses,
        LineDistributedInputs,
        LineDistributedOutputs,
        LineDistributedInternalVariables,
        LineDistributedInitialValues>;

    inline constexpr LineDistributedManifest LINEDISTRIBUTED_MANIFEST{
        .class_name     = "LineDistributed",
        .description    = "Polyphase distributed line",
        .parameters     = {{
            {LineDistributedParameters::N, "-", "N", "Number of phases"},
            {LineDistributedParameters::K, "-", "K", "Number of conductors"},
            {LineDistributedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineDistributedParameters::Yc, "S", "\\mathbf{Y}^{\\mathrm c}", "Characteristic admittance"},
            {LineDistributedParameters::H, "-", "\\mathbf{H}", "Current propagation"},
        }},
        .buses          = {{
            {LineDistributedBuses::bus1, "Bus at terminal 1"},
            {LineDistributedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {{
            {LineDistributedInputs::yc1, "Terminal 1 admittance states"},
            {LineDistributedInputs::yc2, "Terminal 2 admittance states"},
            {LineDistributedInputs::h21, "Incident current arriving at terminal 1"},
            {LineDistributedInputs::h12, "Incident current arriving at terminal 2"},
        }},
        .outputs        = {{
            {LineDistributedOutputs::i_c1, "Characteristic current at terminal 1"},
            {LineDistributedOutputs::i_c2, "Characteristic current at terminal 2"},
            {LineDistributedOutputs::i_inc1, "Incident current at terminal 1"},
            {LineDistributedOutputs::i_inc2, "Incident current at terminal 2"},
        }},
        .variables      = {{
            {LineDistributedInternalVariables::i_ref1, "A", "Reflected current at terminal 1"},
            {LineDistributedInternalVariables::i_ref2, "A", "Reflected current at terminal 2"},
        }},
        .initial_values = {{
            {LineDistributedInitialValues::i_ref1, "A", "Reflected current at terminal 1"},
            {LineDistributedInitialValues::i_ref2, "A", "Reflected current at terminal 2"},
        }}};

    static_assert(LINEDISTRIBUTED_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit

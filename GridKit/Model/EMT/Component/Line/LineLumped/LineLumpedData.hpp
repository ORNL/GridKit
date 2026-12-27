/**
 * @file LineLumpedData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT lumped lines.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `LineLumped`
    enum class LineLumpedParameters : size_t
    {
      num_phases,     ///< Number of phases
      num_conductors, ///< Number of conductors
      conductors,     ///< Phase of each conductor, from 1
      dx,             ///< Segment length [m]
      Zp,             ///< Series impedance per unit length, one row and column per conductor
      Yp,             ///< Shunt admittance per unit length, one row and column per conductor
    };

    /// Buses of a `LineLumped`
    enum class LineLumpedBuses : size_t
    {
      bus1, ///< Bus at terminal 1
      bus2, ///< Bus at terminal 2
    };

    /// Signal inputs of a `LineLumped`
    enum class LineLumpedSignalInputs : size_t
    {
    };

    /// Signal outputs of a `LineLumped`
    enum class LineLumpedSignalOutputs : size_t
    {
      i12, ///< Series current of each conductor from terminal 1 to terminal 2 [A]
    };

    /// Monitorable variables of a `LineLumped`
    enum class LineLumpedMonitorableVariables : size_t
    {
      i12, ///< Series current of each conductor from terminal 1 to terminal 2 [A]
    };

    /// Initial values of a `LineLumped`
    enum class LineLumpedInitialValues : size_t
    {
      i12, ///< Series current of each conductor from terminal 1 to terminal 2
    };

    /// Contains modeling data for a `LineLumped`
    template <typename real_type, typename index_type>
    using LineLumpedData =
        ComponentData<real_type,
                      index_type,
                      LineLumpedParameters,
                      LineLumpedBuses,
                      LineLumpedSignalInputs,
                      LineLumpedSignalOutputs,
                      LineLumpedMonitorableVariables,
                      LineLumpedInitialValues>;

    /// Type of the manifest of a `LineLumped`
    using LineLumpedManifest = ComponentManifest<LineLumpedParameters,
                                                 LineLumpedBuses,
                                                 LineLumpedSignalInputs,
                                                 LineLumpedSignalOutputs,
                                                 LineLumpedMonitorableVariables,
                                                 LineLumpedInitialValues>;

    /// Units, symbols and descriptions of a `LineLumped`
    inline constexpr LineLumpedManifest LINELUMPED_MANIFEST{
        .class_name     = "LineLumped",
        .description    = "Polyphase lumped line",
        .parameters     = {{
            {LineLumpedParameters::num_phases, "-", "N", "Number of phases"},
            {LineLumpedParameters::num_conductors, "-", "K", "Number of conductors"},
            {LineLumpedParameters::conductors, "-", "\\mathbf{c}", "Phase of each conductor, from 1"},
            {LineLumpedParameters::dx, "m", "\\Delta x", "Segment length"},
            {LineLumpedParameters::Zp, "\\Omega/m", "\\mathbf{z}", "Series impedance per unit length, one row and column per conductor"},
            {LineLumpedParameters::Yp, "S/m", "\\mathbf{y}", "Shunt admittance per unit length, one row and column per conductor"},
        }},
        .buses          = {{
            {LineLumpedBuses::bus1, "Bus at terminal 1"},
            {LineLumpedBuses::bus2, "Bus at terminal 2"},
        }},
        .inputs         = {},
        .outputs        = {{
            {LineLumpedSignalOutputs::i12, "Series current of each conductor from terminal 1 to terminal 2"},
        }},
        .monitors       = {{
            {LineLumpedMonitorableVariables::i12, "A", "Series current of each conductor from terminal 1 to terminal 2"},
        }},
        .initial_values = {{
            {LineLumpedInitialValues::i12, "A", "Series current of each conductor from terminal 1 to terminal 2"},
        }},
    };

    static_assert(LINELUMPED_MANIFEST.complete() && LINELUMPED_MANIFEST.signalsComplete());
  } // namespace EMT
} // namespace GridKit

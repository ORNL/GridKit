/**
 * @file IeelData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for the IEEL load model.
 */

#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Parameter keys for the IEEL load model.
    enum class IeelParameters : size_t
    {
      a1, ///< \f$a_1\f$ Active-power fraction 1
      a2, ///< \f$a_2\f$ Active-power fraction 2
      a3, ///< \f$a_3\f$ Active-power fraction 3
      a4, ///< \f$a_4\f$ Reactive-power fraction 1
      a5, ///< \f$a_5\f$ Reactive-power fraction 2
      a6, ///< \f$a_6\f$ Reactive-power fraction 3
      a7, ///< \f$a_7\f$ Active-power frequency coefficient
      a8, ///< \f$a_8\f$ Reactive-power frequency coefficient
      n1, ///< \f$n_1\f$ Active-power exponent 1
      n2, ///< \f$n_2\f$ Active-power exponent 2
      n3, ///< \f$n_3\f$ Active-power exponent 3
      n4, ///< \f$n_4\f$ Reactive-power exponent 1
      n5, ///< \f$n_5\f$ Reactive-power exponent 2
      n6, ///< \f$n_6\f$ Reactive-power exponent 3
    };

    /// Buses for the IEEL load model.
    enum class IeelBuses : size_t
    {
      bus, ///< Terminal bus ID
    };

    /// Signal inputs for the IEEL load model.
    enum class IeelSignalInputs : size_t
    {
      freq, ///< Optional bus frequency, absolute per unit signal ID
    };

    /// Signal outputs for the IEEL load model.
    enum class IeelSignalOutputs : size_t
    {
    };

    /// Variables available through the monitor interface.
    enum class IeelMonitorableVariables : size_t
    {
      ir, ///< Terminal current, real component (system base)
      ii, ///< Terminal current, imaginary component (system base)
      p,  ///< Active power into the bus (system base)
      q,  ///< Reactive power into the bus (system base)
    };

    /// Initial values for the IEEL load model.
    enum class IeelInitialValues : size_t
    {
      ir,         ///< Initial real terminal current into the bus on system base
      ii,         ///< Initial imaginary terminal current into the bus on system base
      in_service, ///< Initial service status
      freq,       ///< Bus frequency, absolute per unit
    };

    /**
     * @brief Model data for IEEL: parameters, ports, and monitored variables.
     *
     * @tparam real_type Real parameter value type.
     * @tparam index_type Integer index type.
     *
     * @see Ieel
     */
    template <typename real_type, typename index_type>
    using IeelData =
        ComponentData<real_type,
                      index_type,
                      IeelParameters,
                      IeelBuses,
                      IeelSignalInputs,
                      IeelSignalOutputs,
                      IeelMonitorableVariables,
                      IeelInitialValues>;

    /// Type of the manifest of the IEEL data
    using IeelManifest = ComponentManifest<IeelParameters,
                                           IeelBuses,
                                           IeelSignalInputs,
                                           IeelSignalOutputs,
                                           IeelMonitorableVariables,
                                           IeelInitialValues>;

    /// Units, symbols and descriptions of the IEEL data
    inline constexpr IeelManifest IEEL_MANIFEST{
        .class_name     = "Ieel",
        .description    = "Exponential voltage- and frequency-dependent load model",
        .parameters     = {{
            {IeelParameters::a1, "p.u.", "a_1", "Active-power fraction 1"},
            {IeelParameters::a2, "p.u.", "a_2", "Active-power fraction 2"},
            {IeelParameters::a3, "p.u.", "a_3", "Active-power fraction 3"},
            {IeelParameters::a4, "p.u.", "a_4", "Reactive-power fraction 1"},
            {IeelParameters::a5, "p.u.", "a_5", "Reactive-power fraction 2"},
            {IeelParameters::a6, "p.u.", "a_6", "Reactive-power fraction 3"},
            {IeelParameters::a7, "p.u.", "a_7", "Active-power frequency coefficient"},
            {IeelParameters::a8, "p.u.", "a_8", "Reactive-power frequency coefficient"},
            {IeelParameters::n1, "-", "n_1", "Active-power exponent 1"},
            {IeelParameters::n2, "-", "n_2", "Active-power exponent 2"},
            {IeelParameters::n3, "-", "n_3", "Active-power exponent 3"},
            {IeelParameters::n4, "-", "n_4", "Reactive-power exponent 1"},
            {IeelParameters::n5, "-", "n_5", "Reactive-power exponent 2"},
            {IeelParameters::n6, "-", "n_6", "Reactive-power exponent 3"},
        }},
        .buses          = {{
            {IeelBuses::bus, "Terminal bus"},
        }},
        .inputs         = {{
            {IeelSignalInputs::freq, "Bus frequency, absolute per unit"},
        }},
        .outputs        = {},
        .monitors       = {{
            {IeelMonitorableVariables::ir, "p.u.", "Terminal current, real component, system base"},
            {IeelMonitorableVariables::ii, "p.u.", "Terminal current, imaginary component, system base"},
            {IeelMonitorableVariables::p, "p.u.", "Active power into the bus, system base"},
            {IeelMonitorableVariables::q, "p.u.", "Reactive power into the bus, system base"},
        }},
        .initial_values = {{
            {IeelInitialValues::ir, "p.u.", "Initial real terminal current into the bus on system base"},
            {IeelInitialValues::ii, "p.u.", "Initial imaginary terminal current into the bus on system base"},
            {IeelInitialValues::in_service, "boolean", "Initial service status"},
            {IeelInitialValues::freq, "p.u.", "Bus frequency, absolute per unit"},
        }},
    };

    static_assert(IEEL_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit

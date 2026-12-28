/**
 * @file RegcaData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT renewable energy generator/converter models.
 */

#pragma once

#include <cstddef>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of a `Regca`
    enum class RegcaParameters : size_t
    {
      mva,    ///< Component power base [MVA]
      Tg,     ///< Time constant of the currents [s]
      TM,     ///< Time constant of the current ceiling [s]
      Rqmax,  ///< Upper rate limit of the reactive current, none when zero [p.u./s]
      Rqmin,  ///< Lower rate limit of the reactive current, none when zero [p.u./s]
      Rpmax,  ///< Maximum recovery rate of the ceiling [p.u./s]
      IL1,    ///< Full ceiling target [p.u.]
      VL0,    ///< Voltage at which the ceiling target is zero [p.u.]
      VL1,    ///< Voltage at which the ceiling target is full [p.u.]
      VA0,    ///< Voltage at which no current is available [p.u.]
      VA1,    ///< Voltage at which the whole ceiling is available [p.u.]
      Vhvmax, ///< Voltage above which reactive current is absorbed [p.u.]
      Khv,    ///< Gain of the voltage response [p.u.]
      Qmin,   ///< Lower bound of the reduced order [p.u.]
    };

    /// Buses of a `Regca`
    enum class RegcaBuses : size_t
    {
      bus, ///< Bus of the converter
    };

    /// Signal inputs of a `Regca`
    enum class RegcaSignalInputs : size_t
    {
      vt,    ///< Terminal voltage magnitude [p.u.]
      theta, ///< Angle of the terminal voltage [rad]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Signal outputs of a `Regca`
    enum class RegcaSignalOutputs : size_t
    {
      i, ///< Current injection into the bus, phases a, b and c [A]
    };

    /// Monitorable variables of a `Regca`
    enum class RegcaMonitorableVariables : size_t
    {
      il, ///< Recovering active-current ceiling on the system base [p.u.]
      ip, ///< Active current on the system base [p.u.]
      iq, ///< Reactive current on the system base [p.u.]
      i,  ///< Current injection into the bus [A]
    };

    /// Initial values of a `Regca`
    enum class RegcaInitialValues : size_t
    {
      vt,    ///< Terminal voltage magnitude
      theta, ///< Angle of the terminal voltage
      ipcmd, ///< Active-current order
      iqcmd, ///< Reactive-current order
      i,     ///< Current injection into the bus
    };

    /// Contains modeling data for a `Regca`
    template <typename real_type, typename index_type>
    using RegcaData =
        ComponentData<real_type,
                      index_type,
                      RegcaParameters,
                      RegcaBuses,
                      RegcaSignalInputs,
                      RegcaSignalOutputs,
                      RegcaMonitorableVariables,
                      RegcaInitialValues>;

    /// Type of the manifest of a `Regca`
    using RegcaManifest = ComponentManifest<RegcaParameters,
                                            RegcaBuses,
                                            RegcaSignalInputs,
                                            RegcaSignalOutputs,
                                            RegcaMonitorableVariables,
                                            RegcaInitialValues>;

    /// Units, symbols and descriptions of a `Regca`
    inline constexpr RegcaManifest REGCA_MANIFEST{
        .class_name     = "Regca",
        .description    = "Converter as a current source that follows limited current orders",
        .parameters     = {{
            {RegcaParameters::mva, "MVA", "S^\\mathrm{base}", "Component power base"},
            {RegcaParameters::Tg, "s", "T_g", "Time constant of the currents"},
            {RegcaParameters::TM, "s", "T_M", "Time constant of the current ceiling"},
            {RegcaParameters::Rqmax, "p.u./s", "R_q^{\\max}", "Upper rate limit of the reactive current, none when zero"},
            {RegcaParameters::Rqmin, "p.u./s", "R_q^{\\min}", "Lower rate limit of the reactive current, none when zero"},
            {RegcaParameters::Rpmax, "p.u./s", "R_p^{\\max}", "Maximum recovery rate of the ceiling"},
            {RegcaParameters::IL1, "p.u.", "I_{L1}", "Full ceiling target"},
            {RegcaParameters::VL0, "p.u.", "V_{L0}", "Voltage at which the ceiling target is zero"},
            {RegcaParameters::VL1, "p.u.", "V_{L1}", "Voltage at which the ceiling target is full"},
            {RegcaParameters::VA0, "p.u.", "V_{A0}", "Voltage at which no current is available"},
            {RegcaParameters::VA1, "p.u.", "V_{A1}", "Voltage at which the whole ceiling is available"},
            {RegcaParameters::Vhvmax, "p.u.", "V_\\mathrm{hv}^{\\max}", "Voltage above which reactive current is absorbed"},
            {RegcaParameters::Khv, "p.u.", "K_\\mathrm{hv}", "Gain of the voltage response"},
            {RegcaParameters::Qmin, "p.u.", "Q^{\\min}", "Lower bound of the reduced order"},
        }},
        .buses          = {{
            {RegcaBuses::bus, "Bus of the converter"},
        }},
        .inputs         = {{
            {RegcaSignalInputs::vt, "Terminal voltage magnitude"},
            {RegcaSignalInputs::theta, "Angle of the terminal voltage"},
            {RegcaSignalInputs::ipcmd, "Active-current order on the system base"},
            {RegcaSignalInputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .outputs        = {{
            {RegcaSignalOutputs::i, "Current injection into the bus, phases a, b and c"},
        }},
        .monitors       = {{
            {RegcaMonitorableVariables::il, "p.u.", "Recovering active-current ceiling on the system base"},
            {RegcaMonitorableVariables::ip, "p.u.", "Active current on the system base"},
            {RegcaMonitorableVariables::iq, "p.u.", "Reactive current on the system base"},
            {RegcaMonitorableVariables::i, "A", "Current injection into the bus"},
        }},
        .initial_values = {{
            {RegcaInitialValues::vt, "p.u.", "Terminal voltage magnitude"},
            {RegcaInitialValues::theta, "rad", "Angle of the terminal voltage"},
            {RegcaInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {RegcaInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
            {RegcaInitialValues::i, "A", "Current injection into the bus"},
        }},
    };

    static_assert(REGCA_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit

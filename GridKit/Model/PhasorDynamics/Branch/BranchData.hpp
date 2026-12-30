/**
 * @file BranchData.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @brief Modeling data for branches
 *
 */
#pragma once

#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Initial parameters for a branch
    enum class BranchParameters : size_t
    {
      R,    ///< \f$R\f$ Branch series resistance [p.u.]
      X,    ///< \f$X\f$ Branch series reactance [p.u.]
      G,    ///< \f$G\f$ Total line shunt conductance, split equally between the two terminals [p.u.]
      B,    ///< \f$B\f$ Total line shunt susceptance, split equally between the two terminals [p.u.]
      Gmag, ///< \f$G_{\mathrm{mag}}\f$ Magnetizing shunt conductance at bus 1, the tapped side [p.u.]
      Bmag, ///< \f$B_{\mathrm{mag}}\f$ Magnetizing shunt susceptance at bus 1, the tapped side [p.u.]
    };

    /// Buses for a branch
    enum class BranchBuses : size_t
    {
      bus1, ///< \f$V_{\mathrm{r}1},V_{\mathrm{i}1}\f$ Required Known bus-1 terminal voltage, the tapped side [p.u.]
      bus2, ///< \f$V_{\mathrm{r}2},V_{\mathrm{i}2}\f$ Required Known bus-2 terminal voltage [p.u.]
    };

    /// Signal inputs supported for a branch
    enum class BranchSignalInputs : size_t
    {
      trip1, ///< Active-high trip command at bus 1
      trip2, ///< Active-high trip command at bus 2
    };

    /// Current signals in BranchCouplingTerms order.
    enum class BranchSignalOutputs : size_t
    {
      ir1,
      ii1,
      ir2,
      ii2,
    };

    /// Variables able to be monitored for a branch
    enum class BranchMonitorableVariables : size_t
    {
      ir1, ///< \f$I_{\mathrm{r}1}\f$ Bus-1 terminal-current real component [p.u.]
      ii1, ///< \f$I_{\mathrm{i}1}\f$ Bus-1 terminal-current imaginary component [p.u.]
      im1, ///< \f$I_{\mathrm{m}1}\f$ Bus-1 terminal-current magnitude [p.u.]
      p1,  ///< \f$P_1\f$ Bus-1 terminal active power [p.u.]
      q1,  ///< \f$Q_1\f$ Bus-1 terminal reactive power [p.u.]
      ir2, ///< \f$I_{\mathrm{r}2}\f$ Bus-2 terminal-current real component [p.u.]
      ii2, ///< \f$I_{\mathrm{i}2}\f$ Bus-2 terminal-current imaginary component [p.u.]
      im2, ///< \f$I_{\mathrm{m}2}\f$ Bus-2 terminal-current magnitude [p.u.]
      p2,  ///< \f$P_2\f$ Bus-2 terminal active power [p.u.]
      q2,  ///< \f$Q_2\f$ Bus-2 terminal reactive power [p.u.]
    };

    /// Initial values supported for a branch
    enum class BranchInitialValues : size_t
    {
      trip1,      ///< Initial trip command at bus 1, defaults to zero
      trip2,      ///< Initial trip command at bus 2, defaults to zero
      ir1,        ///< \f$I_{r1}\f$ Initial real current into bus 1 on system base
      ii1,        ///< \f$I_{i1}\f$ Initial imaginary current into bus 1 on system base
      ir2,        ///< \f$I_{r2}\f$ Initial real current into bus 2 on system base
      ii2,        ///< \f$I_{i2}\f$ Initial imaginary current into bus 2 on system base
      in_service, ///< Initial service status; defaults to true
      tap,        ///< Initial off-nominal tap magnitude on the bus-1 side [p.u.]; defaults to one
      phase,      ///< Initial phase-shift angle [rad]; defaults to zero
    };

    /**
     * @brief Contains modeling data for a Branch
     *
     * @tparam real_type  Real parameter data type
     * @tparam index_type Integer parameter data type
     *
     * Integer parameters are of the same type as matrix and vector indices.
     */
    template <typename real_type, typename index_type>
    using BranchData =
        ComponentData<real_type,
                      index_type,
                      BranchParameters,
                      BranchBuses,
                      BranchSignalInputs,
                      BranchSignalOutputs,
                      BranchMonitorableVariables,
                      BranchInitialValues>;

    /// Type of the manifest of the Branch data
    using BranchManifest = ComponentManifest<BranchParameters,
                                             BranchBuses,
                                             BranchSignalInputs,
                                             BranchSignalOutputs,
                                             BranchMonitorableVariables,
                                             BranchInitialValues>;

    /// Units, symbols and descriptions of the Branch data
    inline constexpr BranchManifest BRANCH_MANIFEST{
        .class_name     = "Branch",
        .description    = "Two-terminal pi branch with an optional off-nominal tap and phase shift",
        .parameters     = {{
            {BranchParameters::R, "p.u.", "R", "Branch series resistance"},
            {BranchParameters::X, "p.u.", "X", "Branch series reactance"},
            {BranchParameters::G, "p.u.", "G", "Total line shunt conductance"},
            {BranchParameters::B, "p.u.", "B", "Total line shunt susceptance"},
            {BranchParameters::Gmag, "p.u.", "G_\\mathrm{mag}", "Magnetizing shunt conductance at bus 1"},
            {BranchParameters::Bmag, "p.u.", "B_\\mathrm{mag}", "Magnetizing shunt susceptance at bus 1"},
        }},
        .buses          = {{
            {BranchBuses::bus1, "Required bus-1 terminal, the tapped side"},
            {BranchBuses::bus2, "Required bus-2 terminal"},
        }},
        .inputs         = {{
            {BranchSignalInputs::trip1, "Optional trip command at bus 1"},
            {BranchSignalInputs::trip2, "Optional trip command at bus 2"},
        }},
        .outputs        = {{
            {BranchSignalOutputs::ir1, "Real current into bus 1"},
            {BranchSignalOutputs::ii1, "Imaginary current into bus 1"},
            {BranchSignalOutputs::ir2, "Real current into bus 2"},
            {BranchSignalOutputs::ii2, "Imaginary current into bus 2"},
        }},
        .monitors       = {{
            {BranchMonitorableVariables::ir1, "p.u.", "Terminal current into bus 1, real component"},
            {BranchMonitorableVariables::ii1, "p.u.", "Terminal current into bus 1, imaginary component"},
            {BranchMonitorableVariables::im1, "p.u.", "Terminal current magnitude, bus 1"},
            {BranchMonitorableVariables::p1, "p.u.", "Active power entering bus 1"},
            {BranchMonitorableVariables::q1, "p.u.", "Reactive power entering bus 1"},
            {BranchMonitorableVariables::ir2, "p.u.", "Terminal current into bus 2, real component"},
            {BranchMonitorableVariables::ii2, "p.u.", "Terminal current into bus 2, imaginary component"},
            {BranchMonitorableVariables::im2, "p.u.", "Terminal current magnitude, bus 2"},
            {BranchMonitorableVariables::p2, "p.u.", "Active power entering bus 2"},
            {BranchMonitorableVariables::q2, "p.u.", "Reactive power entering bus 2"},
        }},
        .initial_values = {{
            {BranchInitialValues::trip1, "-", "Initial trip command at bus 1, defaults to zero"},
            {BranchInitialValues::trip2, "-", "Initial trip command at bus 2, defaults to zero"},
            {BranchInitialValues::ir1, "p.u.", "Initial real current into bus 1 on system base"},
            {BranchInitialValues::ii1, "p.u.", "Initial imaginary current into bus 1 on system base"},
            {BranchInitialValues::ir2, "p.u.", "Initial real current into bus 2 on system base"},
            {BranchInitialValues::ii2, "p.u.", "Initial imaginary current into bus 2 on system base"},
            {BranchInitialValues::in_service, "binary", "Initial service status, defaults to true"},
            {BranchInitialValues::tap, "p.u.", "Initial off-nominal tap magnitude on the bus-1 side, defaults to one"},
            {BranchInitialValues::phase, "rad", "Initial phase-shift angle, defaults to zero"},
        }},
    };

    static_assert(BRANCH_MANIFEST.complete());
  } // namespace PhasorDynamics
} // namespace GridKit

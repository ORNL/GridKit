/**
 * @file CurrentControlData.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Modeling data for EMT current controls.
 */

#pragma once

#include <cstddef>
#include <tuple>

#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Inputs of a `CurrentControl`
    enum class CurrentControlInputs : size_t
    {
      vpos,  ///< \f$v_+\f$ Positive DC terminal voltage [V]
      vneg,  ///< \f$v_-\f$ Negative DC terminal voltage [V]
      vdq,   ///< \f$\mathbf{v}_\mathrm{dq}\f$ Voltages, d then q [V]
      idq,   ///< \f$\mathbf{i}_\mathrm{dq}\f$ Currents, d then q [A]
      omega, ///< \f$\omega\f$ Frequency [rad/s]
      axis,  ///< \f$(c, s)\f$ Active-current unit direction in dq coordinates
      ip,    ///< \f$i_p\f$ Active-current order [p.u.]
      iq,    ///< \f$i_q\f$ Reactive-current order [p.u.]
    };

    /// Parameters of a `CurrentControl`
    enum class CurrentControlParameters : size_t
    {
      V,    ///< \f$V\f$ Rated line-to-line RMS voltage [V]
      Kp,   ///< \f$K_P\f$ Proportional gain [Ohm]
      Ki,   ///< \f$K_I\f$ Integral gain [Ohm/s]
      L,    ///< \f$L\f$ Decoupling inductance [H]
      Mmax, ///< \f$M^{\max}\f$ Maximum modulation magnitude
      C,    ///< \f$C\f$ Filter capacitance for grid-current commands [F]
      G,    ///< Conductance in parallel with the filter capacitor [S]
    };

    enum class CurrentControlInternalVariables : size_t
    {
      xdq, ///< \f$\mathbf{x}_\mathrm{dq}\f$ Integrator states [V]
      mdq, ///< \f$\mathbf{m}_\mathrm{dq}\f$ Modulation signals
    };

    enum class CurrentControlInitialValues : size_t
    {
      vpos,
      vneg,
      vdq,
      idq,
      omega,
      axis,
      ip,
      iq,
      mdq,
    };

    /// Data of a `CurrentControl`
    template <typename RealT, typename IdxT>
    struct CurrentControlData
    {
      using InitialValues = CurrentControlInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      using Parameters = CurrentControlParameters;

      RealT V{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};
      RealT L{ZERO<RealT>};
      RealT Mmax{ONE<RealT>};
      RealT C{ZERO<RealT>};
      RealT G{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::V, &CurrentControlData::V},
                                             Parameter{Parameters::Kp, &CurrentControlData::Kp},
                                             Parameter{Parameters::Ki, &CurrentControlData::Ki},
                                             Parameter{Parameters::L, &CurrentControlData::L},
                                             Parameter{Parameters::Mmax, &CurrentControlData::Mmax},
                                             Parameter{Parameters::C, &CurrentControlData::C},
                                             Parameter{Parameters::G, &CurrentControlData::G}};
    };

    using CurrentControlManifest = ComponentManifest<CurrentControlParameters, Utilities::EmptyEnum, CurrentControlInputs, Utilities::EmptyEnum, CurrentControlInternalVariables, CurrentControlInitialValues>;

    inline constexpr CurrentControlManifest CURRENTCONTROL_MANIFEST{
        .class_name     = "CurrentControl",
        .description    = "Inner dq current control with modulation limiting",
        .parameters     = {{
            {CurrentControlParameters::V, "V", "V", "Rated line-to-line RMS voltage"},
            {CurrentControlParameters::Kp, "ohm", "K_p", "Proportional gain"},
            {CurrentControlParameters::Ki, "ohm/s", "K_i", "Integral gain"},
            {CurrentControlParameters::L, "H", "L", "Converter-side inductance"},
            {CurrentControlParameters::Mmax, "-", "M^{max}", "Modulation limit"},
            {CurrentControlParameters::C, "F", "C", "Filter capacitance"},
            {CurrentControlParameters::G, "S", "G", "Filter shunt conductance"},
        }},
        .buses          = {},
        .inputs         = {{
            {CurrentControlInputs::vpos, "Positive DC voltage"},
            {CurrentControlInputs::vneg, "Negative DC voltage"},
            {CurrentControlInputs::vdq, "Capacitor voltages in dq"},
            {CurrentControlInputs::idq, "Converter-side currents in dq"},
            {CurrentControlInputs::omega, "Angular frequency"},
            {CurrentControlInputs::axis, "Active-current direction in dq"},
            {CurrentControlInputs::ip, "Active-current order on the system base"},
            {CurrentControlInputs::iq, "Reactive-current order on the system base"},
        }},
        .outputs        = {},
        .variables      = {{
            {CurrentControlInternalVariables::xdq, "V", "PI integrator states"},
            {CurrentControlInternalVariables::mdq, "-", "Modulation signals"},
        }},
        .initial_values = {{
            {CurrentControlInitialValues::vpos, "V", "Positive DC voltage"},
            {CurrentControlInitialValues::vneg, "V", "Negative DC voltage"},
            {CurrentControlInitialValues::vdq, "V", "Capacitor voltages in dq"},
            {CurrentControlInitialValues::idq, "A", "Converter-side currents in dq"},
            {CurrentControlInitialValues::omega, "rad/s", "Angular frequency"},
            {CurrentControlInitialValues::axis, "-", "Active-current direction in dq"},
            {CurrentControlInitialValues::ip, "p.u.", "Active-current order on the system base"},
            {CurrentControlInitialValues::iq, "p.u.", "Reactive-current order on the system base"},
            {CurrentControlInitialValues::mdq, "-", "Modulation signals"},
        }},
    };
    static_assert(CURRENTCONTROL_MANIFEST.complete());
  } // namespace EMT
} // namespace GridKit

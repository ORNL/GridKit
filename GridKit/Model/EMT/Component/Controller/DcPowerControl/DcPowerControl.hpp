/**
 * @file DcPowerControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT DC-DC converter power control.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Buses of a `DcPowerControl`
    enum class DcPowerControlBuses : size_t
    {
      vlow, ///< Low side of the converter, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Parameters of a `DcPowerControl`
    enum class DcPowerControlParameters : size_t
    {
      Tp, ///< Power measurement time constant [s]
      Kp, ///< Proportional gain
      Ki, ///< Integral gain [1/s]
    };

    /// Signal inputs of a `DcPowerControl`
    enum class DcPowerControlSignalInputs : size_t
    {
      i,    ///< Current from the low side [A]
      pref, ///< Power order from the low side on the system base [p.u.]
    };

    /// Signal outputs of a `DcPowerControl`
    enum class DcPowerControlSignalOutputs : size_t
    {
      duty, ///< Duty ratio of the upper switch
    };

    /// Internal variables of a `DcPowerControl`
    enum class DcPowerControlInternalVariables : size_t
    {
      p,    ///< Measured power from the low side on the system base [p.u.]
      x,    ///< Integral state
      duty, ///< Duty ratio of the upper switch
    };

    /// Initial values of a `DcPowerControl`
    enum class DcPowerControlInitialValues : size_t
    {
      i,    ///< Current from the low side
      pref, ///< Power order from the low side on the system base
      duty, ///< Duty ratio of the upper switch
    };

    /// Type of the manifest of a `DcPowerControl`
    using DcPowerControlManifest = ComponentManifest<DcPowerControlParameters, DcPowerControlBuses, DcPowerControlSignalInputs, DcPowerControlSignalOutputs, DcPowerControlInternalVariables, DcPowerControlInitialValues>;

    /// Units, symbols and descriptions of a `DcPowerControl`
    inline constexpr DcPowerControlManifest DCPOWERCONTROL_MANIFEST{
        .class_name     = "DcPowerControl",
        .description    = "DC-DC converter power control",
        .parameters     = {{
            {DcPowerControlParameters::Tp, "s", "T_p", "Power measurement time constant"},
            {DcPowerControlParameters::Kp, "-", "K_P", "Proportional gain"},
            {DcPowerControlParameters::Ki, "1/s", "K_I", "Integral gain"},
        }},
        .buses          = {{
            {DcPowerControlBuses::vlow, "Low side of the converter, whose voltage is read"},
            {DcPowerControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {DcPowerControlSignalInputs::i, "Current from the low side [A]"},
            {DcPowerControlSignalInputs::pref, "Power order from the low side on the system base"},
        }},
        .outputs        = {{
            {DcPowerControlSignalOutputs::duty, "Duty ratio of the upper switch"},
        }},
        .monitors       = {{
            {DcPowerControlInternalVariables::p, "p.u.", "Measured power from the low side on the system base"},
            {DcPowerControlInternalVariables::x, "-", "Integral state"},
            {DcPowerControlInternalVariables::duty, "-", "Duty ratio of the upper switch"},
        }},
        .initial_values = {{
            {DcPowerControlInitialValues::i, "A", "Current from the low side"},
            {DcPowerControlInitialValues::pref, "p.u.", "Power order from the low side on the system base"},
            {DcPowerControlInitialValues::duty, "-", "Duty ratio of the upper switch"},
        }},
    };

    static_assert(DCPOWERCONTROL_MANIFEST.complete());

    /// DC-DC converter power control, with the bus voltages and the signals in their EMT units
    template <typename RealT, typename IdxT>
    struct DcPowerControlData
    {
      using Parameters        = DcPowerControlParameters;
      using InternalVariables = DcPowerControlInternalVariables;
      using Buses             = DcPowerControlBuses;
      using SignalInputs      = DcPowerControlSignalInputs;
      using SignalOutputs     = DcPowerControlSignalOutputs;
      using InitialValues     = DcPowerControlInitialValues;

      static constexpr const auto& MANIFEST = DCPOWERCONTROL_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{InternalVariables::duty};

      static constexpr std::array<IdxT, Utilities::enum_size<Buses>()> NUM_BUS_VARIABLES{1, 1};

      RealT Tp{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tp, &DcPowerControlData::Tp},
                                             Parameter{Parameters::Kp, &DcPowerControlData::Kp},
                                             Parameter{Parameters::Ki, &DcPowerControlData::Ki}};

      /// No member is derived
      void setDerivedParameters()
      {
      }

      /// Check the parameters
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(Tp > ZERO<RealT>, "Tp must be positive");
        checks.check(Kp > ZERO<RealT> && Ki > ZERO<RealT>, "Kp and Ki must be positive");
      }

      /// Set the measured power, and recover the integral state from the duty ratio
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        y[P] = (w[VLOW] - w[VNEG]) * w[I] / va_system_base;
        y[X] = y[DUTY];
        return 0;
      }

      /// Tag the differential states of a `DcPowerControl`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[P] = true;
        tag[X] = true;
      }

      /// Residuals of the controller, with the power on the system base
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        const T p = (w[VLOW] - w[VNEG]) * w[I] / va_system_base;

        // A higher duty ratio reduces the current from the low side
        const T duty = y[X] + Kp * (y[P] - w[PREF]);

        f[P]    = -yp[P] + (p - y[P]) / Tp;
        f[X]    = -yp[X] + Ki / Kp * (y[DUTY] - y[X]);
        f[DUTY] = -y[DUTY] + Math::clamp(duty, ZERO<RealT>, ONE<RealT>);
      }

    private:
      // Indices of the internal variables, in DcPowerControlInternalVariables order
      enum : size_t
      {
        P    = static_cast<size_t>(InternalVariables::p),
        X    = static_cast<size_t>(InternalVariables::x),
        DUTY = static_cast<size_t>(InternalVariables::duty),
      };

      // Offsets of the bus voltages, then of the signal inputs in DcPowerControlSignalInputs order
      enum : size_t
      {
        VLOW = static_cast<size_t>(Buses::vlow),
        VNEG = static_cast<size_t>(Buses::vneg),
        I    = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::i),
        PREF = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::pref),
      };
    };

    /// DC-DC converter power control
    template <typename scalar_type, typename index_type>
    using DcPowerControl = Controller<DcPowerControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

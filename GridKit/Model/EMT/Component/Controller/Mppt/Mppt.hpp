/**
 * @file Mppt.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT maximum power point tracking.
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
    /// Buses of an `Mppt`
    enum class MpptBuses : size_t
    {
      vpos, ///< Positive terminal of the array, whose voltage is read
      vneg, ///< Negative terminal of the array, whose voltage is read
    };

    /// Parameters of an `Mppt`
    enum class MpptParameters : size_t
    {
      Tp,   ///< Voltage and power measurement time constant [s]
      Veps, ///< Voltage ripple below which the slope of the power is attenuated [V]
      Km,   ///< Tracking gain [V^2/s]
      Kp,   ///< Voltage proportional gain [p.u./V]
      Ki,   ///< Voltage integral gain [p.u./(V s)]
    };

    /// Signal inputs of an `Mppt`
    enum class MpptSignalInputs : size_t
    {
      i, ///< Current of the array [A]
    };

    /// Signal outputs of an `Mppt`
    enum class MpptSignalOutputs : size_t
    {
      pref, ///< Power order on the system base [p.u.]
    };

    /// Internal variables of an `Mppt`
    enum class MpptInternalVariables : size_t
    {
      v,    ///< Measured voltage of the array [V]
      p,    ///< Measured power of the array on the system base [p.u.]
      vref, ///< Voltage reference [V]
      x,    ///< Integral state [p.u.]
      pref, ///< Power order on the system base [p.u.]
    };

    /// Initial values of an `Mppt`
    enum class MpptInitialValues : size_t
    {
      i,    ///< Current of the array
      pref, ///< Power order on the system base
    };

    /// Type of the manifest of an `Mppt`
    using MpptManifest = ComponentManifest<MpptParameters, MpptBuses, MpptSignalInputs, MpptSignalOutputs, MpptInternalVariables, MpptInitialValues>;

    /// Units, symbols and descriptions of an `Mppt`
    inline constexpr MpptManifest MPPT_MANIFEST{
        .class_name     = "Mppt",
        .description    = "Maximum power point tracking of a photovoltaic array",
        .parameters     = {{
            {MpptParameters::Tp, "s", "T_p", "Voltage and power measurement time constant"},
            {MpptParameters::Veps, "V", "V_\\epsilon", "Voltage ripple below which the slope of the power is attenuated"},
            {MpptParameters::Km, "V^2/s", "K_m", "Tracking gain"},
            {MpptParameters::Kp, "p.u./V", "K_P", "Voltage proportional gain"},
            {MpptParameters::Ki, "p.u./(V s)", "K_I", "Voltage integral gain"},
        }},
        .buses          = {{
            {MpptBuses::vpos, "Positive terminal of the array, whose voltage is read"},
            {MpptBuses::vneg, "Negative terminal of the array, whose voltage is read"},
        }},
        .inputs         = {{
            {MpptSignalInputs::i, "Current of the array [A]"},
        }},
        .outputs        = {{
            {MpptSignalOutputs::pref, "Power order on the system base"},
        }},
        .monitors       = {{
            {MpptInternalVariables::v, "V", "Measured voltage of the array"},
            {MpptInternalVariables::p, "p.u.", "Measured power of the array on the system base"},
            {MpptInternalVariables::vref, "V", "Voltage reference"},
            {MpptInternalVariables::x, "p.u.", "Integral state"},
            {MpptInternalVariables::pref, "p.u.", "Power order on the system base"},
        }},
        .initial_values = {{
            {MpptInitialValues::i, "A", "Current of the array"},
            {MpptInitialValues::pref, "p.u.", "Power order on the system base"},
        }},
    };

    static_assert(MPPT_MANIFEST.complete());

    /// Maximum power point tracking, with the bus voltages and the signals in their EMT units
    template <typename RealT, typename IdxT>
    struct MpptData
    {
      using Parameters        = MpptParameters;
      using InternalVariables = MpptInternalVariables;
      using Buses             = MpptBuses;
      using SignalInputs      = MpptSignalInputs;
      using SignalOutputs     = MpptSignalOutputs;
      using InitialValues     = MpptInitialValues;

      static constexpr const auto& MANIFEST = MPPT_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{InternalVariables::pref};

      static constexpr std::array<IdxT, Utilities::enum_size<Buses>()> NUM_BUS_VARIABLES{1, 1};

      RealT Tp{ZERO<RealT>};
      RealT Veps{ZERO<RealT>};
      RealT Km{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tp, &MpptData::Tp},
                                             Parameter{Parameters::Veps, &MpptData::Veps},
                                             Parameter{Parameters::Km, &MpptData::Km},
                                             Parameter{Parameters::Kp, &MpptData::Kp},
                                             Parameter{Parameters::Ki, &MpptData::Ki}};

      /// No member is derived
      void setDerivedParameters()
      {
      }

      /// Check the parameters
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(Tp > ZERO<RealT> && Veps > ZERO<RealT> && Km > ZERO<RealT>, "Tp, Veps and Km must be positive");
        checks.check(Kp > ZERO<RealT> && Ki > ZERO<RealT>, "Kp and Ki must be positive");
      }

      /// Start at the voltage of the array, and recover the integral state from the power order
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        y[V]    = w[VPOS] - w[VNEG];
        y[P]    = y[V] * w[I] / va_system_base;
        y[VREF] = y[V];
        y[X]    = y[PREF];
        return 0;
      }

      /// Tag the differential states of an `Mppt`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[V]    = true;
        tag[P]    = true;
        tag[VREF] = true;
        tag[X]    = true;
      }

      /// Residuals of the controller, with the power on the system base
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        const T v  = w[VPOS] - w[VNEG];
        const T dv = v - y[V];
        const T dp = v * w[I] / va_system_base - y[P];

        // The ripple of the converter gives the slope of the power against the voltage
        f[V]    = -yp[V] + dv / Tp;
        f[P]    = -yp[P] + dp / Tp;
        f[VREF] = -yp[VREF] + Km * dp * dv / (dv * dv + Veps * Veps);
        f[X]    = -yp[X] + Ki * (y[V] - y[VREF]);
        f[PREF] = -y[PREF] + y[X] + Kp * (y[V] - y[VREF]);
      }

    private:
      // Indices of the internal variables, in MpptInternalVariables order
      enum : size_t
      {
        V    = static_cast<size_t>(InternalVariables::v),
        P    = static_cast<size_t>(InternalVariables::p),
        VREF = static_cast<size_t>(InternalVariables::vref),
        X    = static_cast<size_t>(InternalVariables::x),
        PREF = static_cast<size_t>(InternalVariables::pref),
      };

      // Offsets of the bus voltages, then of the signal inputs in MpptSignalInputs order
      enum : size_t
      {
        VPOS = static_cast<size_t>(Buses::vpos),
        VNEG = static_cast<size_t>(Buses::vneg),
        I    = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::i),
      };
    };

    /// Maximum power point tracking
    template <typename scalar_type, typename index_type>
    using Mppt = Controller<MpptData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

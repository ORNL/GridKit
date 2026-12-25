/**
 * @file MmcControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT power control with frequency and voltage support.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <tuple>
#include <vector>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Parameters of an `MmcControl`
    enum class MmcControlParameters : size_t
    {
      V,    ///< Rated line-to-line RMS voltage [V]
      Imax, ///< Current limit on the system base [p.u.]
      Tf,   ///< Frequency measurement time constant [s]
      Kd,   ///< Damping gain [p.u.]
      Ki,   ///< Inertia gain [s]
      Kv,   ///< Voltage support gain [p.u.]
    };

    /// Signal inputs of an `MmcControl`
    enum class MmcControlSignalInputs : size_t
    {
      vt,      ///< Line-to-line RMS voltage [V]
      omega,   ///< Angular frequency [rad/s]
      pref,    ///< Active-power order on the system base [p.u.]
      qref,    ///< Reactive-power order on the system base [p.u.]
      vref,    ///< Voltage reference [V]
      support, ///< Share of the frequency and voltage support
    };

    /// Signal outputs of an `MmcControl`
    enum class MmcControlSignalOutputs : size_t
    {
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Internal variables of an `MmcControl`
    enum class MmcControlInternalVariables : size_t
    {
      df,    ///< Measured frequency below the system base [p.u.]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Initial values of an `MmcControl`
    enum class MmcControlInitialValues : size_t
    {
      vt,      ///< Line-to-line RMS voltage
      omega,   ///< Angular frequency
      pref,    ///< Active-power order on the system base
      qref,    ///< Reactive-power order on the system base
      vref,    ///< Voltage reference
      support, ///< Share of the frequency and voltage support
      ipcmd,   ///< Active-current order on the system base
      iqcmd,   ///< Reactive-current order on the system base
    };

    /// Type of the manifest of an `MmcControl`
    using MmcControlManifest = ComponentManifest<MmcControlParameters, Utilities::EmptyEnum, MmcControlSignalInputs, MmcControlSignalOutputs, MmcControlInternalVariables, MmcControlInitialValues>;

    /// Units, symbols and descriptions of an `MmcControl`
    inline constexpr MmcControlManifest MMCCONTROL_MANIFEST{
        .class_name     = "MmcControl",
        .description    = "Power control with frequency and voltage support",
        .parameters     = {{
            {MmcControlParameters::V, "V", "V", "Rated line-to-line RMS voltage"},
            {MmcControlParameters::Imax, "p.u.", "I^{\\max}", "Current limit on the system base"},
            {MmcControlParameters::Tf, "s", "T_f", "Frequency measurement time constant"},
            {MmcControlParameters::Kd, "p.u.", "K_D", "Damping gain"},
            {MmcControlParameters::Ki, "s", "K_I", "Inertia gain"},
            {MmcControlParameters::Kv, "p.u.", "K_V", "Voltage support gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {MmcControlSignalInputs::vt, "Line-to-line RMS voltage [V]"},
            {MmcControlSignalInputs::omega, "Angular frequency [rad/s]"},
            {MmcControlSignalInputs::pref, "Active-power order on the system base"},
            {MmcControlSignalInputs::qref, "Reactive-power order on the system base"},
            {MmcControlSignalInputs::vref, "Voltage reference [V]"},
            {MmcControlSignalInputs::support, "Share of the frequency and voltage support"},
        }},
        .outputs        = {{
            {MmcControlSignalOutputs::ipcmd, "Active-current order on the system base"},
            {MmcControlSignalOutputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .monitors       = {{
            {MmcControlInternalVariables::df, "p.u.", "Measured frequency below the system base"},
            {MmcControlInternalVariables::ipcmd, "p.u.", "Active-current order on the system base"},
            {MmcControlInternalVariables::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
        .initial_values = {{
            {MmcControlInitialValues::vt, "V", "Line-to-line RMS voltage"},
            {MmcControlInitialValues::omega, "rad/s", "Angular frequency"},
            {MmcControlInitialValues::pref, "p.u.", "Active-power order on the system base"},
            {MmcControlInitialValues::qref, "p.u.", "Reactive-power order on the system base"},
            {MmcControlInitialValues::vref, "V", "Voltage reference"},
            {MmcControlInitialValues::support, "-", "Share of the frequency and voltage support"},
            {MmcControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {MmcControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
    };

    static_assert(MMCCONTROL_MANIFEST.complete());

    /// Power control with frequency and voltage support, with the bus voltages and the signals in their EMT units
    template <typename RealT, typename IdxT>
    struct MmcControlData
    {
      using Parameters        = MmcControlParameters;
      using InternalVariables = MmcControlInternalVariables;
      using Buses             = Utilities::EmptyEnum;
      using SignalInputs      = MmcControlSignalInputs;
      using SignalOutputs     = MmcControlSignalOutputs;
      using InitialValues     = MmcControlInitialValues;

      static constexpr const auto& MANIFEST = MMCCONTROL_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{InternalVariables::ipcmd, InternalVariables::iqcmd};

      RealT V{ZERO<RealT>};
      RealT Imax{ZERO<RealT>};
      RealT Tf{ZERO<RealT>};
      RealT Kd{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};
      RealT Kv{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::V, &MmcControlData::V},
                                             Parameter{Parameters::Imax, &MmcControlData::Imax},
                                             Parameter{Parameters::Tf, &MmcControlData::Tf},
                                             Parameter{Parameters::Kd, &MmcControlData::Kd},
                                             Parameter{Parameters::Ki, &MmcControlData::Ki},
                                             Parameter{Parameters::Kv, &MmcControlData::Kv}};

      /// No member is derived
      void setDerivedParameters()
      {
      }

      /// Check the parameters
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(V > ZERO<RealT> && Imax > ZERO<RealT> && Tf > ZERO<RealT>, "V, Imax and Tf must be positive");
        checks.check(Kd >= ZERO<RealT> && Ki >= ZERO<RealT> && Kv >= ZERO<RealT>, "Kd, Ki and Kv must be nonnegative");
      }

      /// Set the measured frequency. The equations check the current orders.
      int initialize(RealT* y, const RealT* w, RealT, RealT freq_system_base) const
      {
        y[DF] = ONE<RealT> - w[OMEGA] / (TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base);
        return 0;
      }

      /// Tag the differential states of a `MmcControl`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[DF] = true;
      }

      /// Residuals of the controller, with the voltage and the frequency in per unit
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT freq_system_base, T* f) const
      {
        const T df   = ONE<RealT> - w[OMEGA] / (TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base);
        const T rate = (df - y[DF]) / Tf;
        const T p    = w[PREF] + w[SUPPORT] * (Kd * y[DF] + Ki * rate);
        const T q    = w[QREF] + w[SUPPORT] * Kv * (w[VREF] - w[VT]) / V;

        // The current stays within `Imax`, and the voltage that divides the power above its floor
        const T v     = Math::max(w[VT] / V, V_MIN);
        const T scale = std::sqrt(Math::max(v * v, (p * p + q * q) / (Imax * Imax)));

        f[DF]    = -yp[DF] + rate;
        f[IPCMD] = -y[IPCMD] + p / scale;
        f[IQCMD] = -y[IQCMD] + q / scale;
      }

      static constexpr RealT V_MIN{0.05}; ///< Lowest voltage that divides the power [p.u.]

    private:
      // Indices of the internal variables, in MmcControlInternalVariables order
      enum : size_t
      {
        DF    = static_cast<size_t>(InternalVariables::df),
        IPCMD = static_cast<size_t>(InternalVariables::ipcmd),
        IQCMD = static_cast<size_t>(InternalVariables::iqcmd),
      };

      // Offsets of the signal inputs in MmcControlSignalInputs order
      enum : size_t
      {
        VT      = static_cast<size_t>(SignalInputs::vt),
        OMEGA   = static_cast<size_t>(SignalInputs::omega),
        PREF    = static_cast<size_t>(SignalInputs::pref),
        QREF    = static_cast<size_t>(SignalInputs::qref),
        VREF    = static_cast<size_t>(SignalInputs::vref),
        SUPPORT = static_cast<size_t>(SignalInputs::support),
      };
    };

    /// Power control with frequency and voltage support
    template <typename scalar_type, typename index_type>
    using MmcControl = Controller<MmcControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

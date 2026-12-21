/**
 * @file MmcControl.hpp
 * @brief MMC power and frequency support control.
 */

#pragma once

#include <numbers>

#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class MmcControlParameters : size_t
    {
      V,
      Imax,
      Tf,
      Kd,
      Ki,
      Kv,
    };

    enum class MmcControlInputs : size_t
    {
      vt,
      omega,
      pref,
      qref,
      vref,
      support,
    };

    enum class MmcControlInternalVariables : size_t
    {
      df,
      ipcmd,
      iqcmd,
    };

    enum class MmcControlInitialValues : size_t
    {
      vt,
      omega,
      pref,
      qref,
      vref,
      support,
    };

    using MmcControlManifest = ComponentManifest<MmcControlParameters, Utilities::EmptyEnum, MmcControlInputs, Utilities::EmptyEnum, MmcControlInternalVariables, MmcControlInitialValues>;

    inline constexpr MmcControlManifest MMCCONTROL_MANIFEST{
        .class_name     = "MmcControl",
        .description    = "MMC power and frequency support control",
        .parameters     = {{
            {MmcControlParameters::V, "V", "V", "Base line-to-line voltage"},
            {MmcControlParameters::Imax, "p.u.", "I_{max}", "Current limit on the system base"},
            {MmcControlParameters::Tf, "s", "T_f", "Frequency filter time constant"},
            {MmcControlParameters::Kd, "p.u.", "K_D", "Damping gain"},
            {MmcControlParameters::Ki, "s", "K_I", "Inertial gain"},
            {MmcControlParameters::Kv, "p.u.", "K_v", "Voltage support gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {MmcControlInputs::vt, "Terminal line-to-line RMS voltage [V]"},
            {MmcControlInputs::omega, "PLL angular frequency [rad/s]"},
            {MmcControlInputs::pref, "Active power order on the system base"},
            {MmcControlInputs::qref, "Reactive power order on the system base"},
            {MmcControlInputs::vref, "Voltage reference [V]"},
            {MmcControlInputs::support, "Frequency and voltage support participation"},
        }},
        .outputs        = {},
        .variables      = {{
            {MmcControlInternalVariables::df, "p.u.", "Filtered frequency deficit"},
            {MmcControlInternalVariables::ipcmd, "p.u.", "Active current command"},
            {MmcControlInternalVariables::iqcmd, "p.u.", "Reactive current command"},
        }},
        .initial_values = {{
            {MmcControlInitialValues::vt, "V", "Terminal voltage"},
            {MmcControlInitialValues::omega, "rad/s", "Angular frequency"},
            {MmcControlInitialValues::pref, "p.u.", "Active power order"},
            {MmcControlInitialValues::qref, "p.u.", "Reactive power order"},
            {MmcControlInitialValues::vref, "V", "Voltage reference"},
            {MmcControlInitialValues::support, "-", "Support participation"},
        }},
    };
    static_assert(MMCCONTROL_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct MmcControlData
    {
      using Parameters                             = MmcControlParameters;
      using Inputs                                 = MmcControlInputs;
      using InternalVariables                      = MmcControlInternalVariables;
      static constexpr std::string_view CLASS_NAME = MMCCONTROL_MANIFEST.class_name;
      using InitialValues                          = MmcControlInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      RealT V{};
      RealT Imax{};
      RealT Tf{};
      RealT Kd{};
      RealT Ki{};
      RealT Kv{};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::V, &MmcControlData::V},
                                             Parameter{Parameters::Imax, &MmcControlData::Imax},
                                             Parameter{Parameters::Tf, &MmcControlData::Tf},
                                             Parameter{Parameters::Kd, &MmcControlData::Kd},
                                             Parameter{Parameters::Ki, &MmcControlData::Ki},
                                             Parameter{Parameters::Kv, &MmcControlData::Kv}};

      void setDerivedParameters()
      {
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(V > 0 && Imax > 0 && Tf > 0, "V, Imax and Tf must be positive");
        checks.check(Kd >= 0 && Ki >= 0 && Kv >= 0, "Support gains must be nonnegative");
      }

      int initialize(RealT* y, const RealT* w, RealT, RealT freq) const
      {
        y[DF] = ONE<RealT> - w[OMEGA] / (TWO<RealT> * std::numbers::pi_v<RealT> * freq);
        commands(y[DF], ZERO<RealT>, w, y[IP], y[IQ]);
        return 0;
      }

      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[DF] = true;
      }

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT freq, T* f) const
      {
        const T deficit = ONE<RealT> - w[OMEGA] / (TWO<RealT> * std::numbers::pi_v<RealT> * freq);
        const T rate    = (deficit - y[DF]) / Tf;
        f[DF]           = rate - yp[DF];
        T ip, iq;
        commands(y[DF], rate, w, ip, iq);
        f[IP] = ip - y[IP];
        f[IQ] = iq - y[IQ];
      }

    private:
      enum : size_t
      {
        VT,
        OMEGA,
        PREF,
        QREF,
        VREF,
        SUPPORT
      };

      enum : size_t
      {
        DF,
        IP,
        IQ
      };

      template <typename T>
      [[gnu::always_inline]] void commands(T df, T rate, const T* w, T& ip, T& iq) const
      {
        const T p     = w[PREF] + w[SUPPORT] * (Kd * df + Ki * rate);
        const T q     = w[QREF] + w[SUPPORT] * Kv * (w[VREF] - w[VT]) / V;
        const T v     = Math::max(w[VT] / V, RealT{0.05});
        const T scale = std::sqrt(Math::max(v * v, (p * p + q * q) / (Imax * Imax)));
        ip            = p / scale;
        iq            = q / scale;
      }
    };

    template <typename scalar_type, typename index_type>
    using MmcControl = Controller<MmcControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

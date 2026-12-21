/**
 * @file DcPowerControl.hpp
 * @brief Active-power control for a bidirectional DC-DC converter.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class DcPowerControlParameters : size_t
    {
      Tp,
      Kp,
      Ki,
    };

    enum class DcPowerControlInputs : size_t
    {
      vlow,
      vneg,
      i,
      pref,
    };

    enum class DcPowerControlInternalVariables : size_t
    {
      p,
      x,
      duty,
    };

    enum class DcPowerControlInitialValues : size_t
    {
      vlow,
      vneg,
      i,
      pref,
      duty,
    };

    using DcPowerControlManifest = ComponentManifest<DcPowerControlParameters, Utilities::EmptyEnum, DcPowerControlInputs, Utilities::EmptyEnum, DcPowerControlInternalVariables, DcPowerControlInitialValues>;

    inline constexpr DcPowerControlManifest DCPOWERCONTROL_MANIFEST{
        .class_name     = "DcPowerControl",
        .description    = "DC-DC active-power control",
        .parameters     = {{
            {DcPowerControlParameters::Tp, "s", "T_p", "Power measurement time constant"},
            {DcPowerControlParameters::Kp, "p.u.", "K_p", "Proportional gain"},
            {DcPowerControlParameters::Ki, "p.u./s", "K_i", "Integral gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {DcPowerControlInputs::vlow, "Positive low-side voltage [V]"},
            {DcPowerControlInputs::vneg, "Common negative voltage [V]"},
            {DcPowerControlInputs::i, "Inductor current toward the switching leg [A]"},
            {DcPowerControlInputs::pref, "Low-side power order on the system base"},
        }},
        .outputs        = {},
        .variables      = {{
            {DcPowerControlInternalVariables::p, "p.u.", "Filtered low-side power on the system base"},
            {DcPowerControlInternalVariables::x, "-", "Power PI state"},
            {DcPowerControlInternalVariables::duty, "-", "Upper switch duty ratio"},
        }},
        .initial_values = {{
            {DcPowerControlInitialValues::vlow, "V", "Positive low-side voltage"},
            {DcPowerControlInitialValues::vneg, "V", "Common negative voltage"},
            {DcPowerControlInitialValues::i, "A", "Inductor current toward the switching leg"},
            {DcPowerControlInitialValues::pref, "p.u.", "Low-side power order on the system base"},
            {DcPowerControlInitialValues::duty, "-", "Upper switch duty ratio"},
        }},
    };
    static_assert(DCPOWERCONTROL_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct DcPowerControlData
    {
      using Parameters        = DcPowerControlParameters;
      using Inputs            = DcPowerControlInputs;
      using InternalVariables = DcPowerControlInternalVariables;
      using InitialValues     = DcPowerControlInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::string_view CLASS_NAME = DCPOWERCONTROL_MANIFEST.class_name;

      RealT Tp{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tp, &DcPowerControlData::Tp},
                                             Parameter{Parameters::Kp, &DcPowerControlData::Kp},
                                             Parameter{Parameters::Ki, &DcPowerControlData::Ki}};

      void setDerivedParameters()
      {
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(std::isfinite(Tp) && Tp > ZERO<RealT>, "Tp must be finite and positive");
        checks.check(std::isfinite(Kp) && Kp > ZERO<RealT>, "Kp must be finite and positive");
        checks.check(std::isfinite(Ki) && Ki > ZERO<RealT>, "Ki must be finite and positive");
      }

      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        y[P] = (w[VLOW] - w[VNEG]) * w[I] / va_system_base;
        y[X] = y[DUTY];
        return 0;
      }

      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[P] = true;
        tag[X] = true;
      }

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Increasing the upper duty reduces current from the low side.
        const T power = (w[VLOW] - w[VNEG]) * w[I] / va_system_base;
        const T duty  = y[X] + Kp * (y[P] - w[PREF]);

        f[P]    = -yp[P] + (power - y[P]) / Tp;
        f[X]    = -yp[X] + Ki / Kp * (y[DUTY] - y[X]);
        f[DUTY] = -y[DUTY] + Math::clamp(duty, ZERO<RealT>, ONE<RealT>);
      }

    private:
      enum : size_t
      {
        VLOW,
        VNEG,
        I,
        PREF,
      };

      enum : size_t
      {
        P,
        X,
        DUTY,
      };
    };

    template <typename scalar_type, typename index_type>
    using DcPowerControl = Controller<DcPowerControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

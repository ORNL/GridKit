/**
 * @file Mppt.hpp
 * @brief Continuous maximum power point tracking for a photovoltaic array.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class MpptParameters : size_t
    {
      Tp,
      Veps,
      Km,
      Kp,
      Ki,
    };

    enum class MpptInputs : size_t
    {
      vpos,
      vneg,
      i,
    };

    enum class MpptInternalVariables : size_t
    {
      v,
      p,
      vref,
      x,
      pref,
    };

    enum class MpptInitialValues : size_t
    {
      vpos,
      vneg,
      i,
      pref,
    };

    using MpptManifest = ComponentManifest<MpptParameters, Utilities::EmptyEnum, MpptInputs, Utilities::EmptyEnum, MpptInternalVariables, MpptInitialValues>;

    inline constexpr MpptManifest MPPT_MANIFEST{
        .class_name     = "Mppt",
        .description    = "PV maximum power point tracking and voltage control",
        .parameters     = {{
            {MpptParameters::Tp, "s", "T_p", "Voltage and power filter time constant"},
            {MpptParameters::Veps, "V", "V_e", "Voltage scale for the slope estimate"},
            {MpptParameters::Km, "V^2/s", "K_m", "Power slope tracking gain"},
            {MpptParameters::Kp, "p.u./V", "K_p", "Voltage proportional gain"},
            {MpptParameters::Ki, "p.u./(V s)", "K_i", "Voltage integral gain"},
        }},
        .buses          = {},
        .inputs         = {{
            {MpptInputs::vpos, "Positive array terminal voltage [V]"},
            {MpptInputs::vneg, "Negative array terminal voltage [V]"},
            {MpptInputs::i, "Array output current [A]"},
        }},
        .outputs        = {},
        .variables      = {{
            {MpptInternalVariables::v, "V", "Filtered array voltage"},
            {MpptInternalVariables::p, "p.u.", "Filtered array power"},
            {MpptInternalVariables::vref, "V", "Array voltage reference"},
            {MpptInternalVariables::x, "p.u.", "Voltage PI state"},
            {MpptInternalVariables::pref, "p.u.", "Low-side power order on the system base"},
        }},
        .initial_values = {{
            {MpptInitialValues::vpos, "V", "Positive array terminal voltage"},
            {MpptInitialValues::vneg, "V", "Negative array terminal voltage"},
            {MpptInitialValues::i, "A", "Array output current"},
            {MpptInitialValues::pref, "p.u.", "Low-side power order on the system base"},
        }},
    };
    static_assert(MPPT_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct MpptData
    {
      using Parameters        = MpptParameters;
      using Inputs            = MpptInputs;
      using InternalVariables = MpptInternalVariables;
      using InitialValues     = MpptInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::string_view CLASS_NAME = MPPT_MANIFEST.class_name;

      RealT Tp{ZERO<RealT>};
      RealT Veps{ZERO<RealT>};
      RealT Km{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Tp, &MpptData::Tp},
                                             Parameter{Parameters::Veps, &MpptData::Veps},
                                             Parameter{Parameters::Km, &MpptData::Km},
                                             Parameter{Parameters::Kp, &MpptData::Kp},
                                             Parameter{Parameters::Ki, &MpptData::Ki}};

      void setDerivedParameters()
      {
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(std::isfinite(Tp) && Tp > ZERO<RealT>, "Tp must be finite and positive");
        checks.check(std::isfinite(Veps) && Veps > ZERO<RealT>, "Veps must be finite and positive");
        checks.check(std::isfinite(Km) && Km > ZERO<RealT>, "Km must be finite and positive");
        checks.check(std::isfinite(Kp) && Kp > ZERO<RealT>, "Kp must be finite and positive");
        checks.check(std::isfinite(Ki) && Ki > ZERO<RealT>, "Ki must be finite and positive");
      }

      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT) const
      {
        y[V]    = w[VPOS] - w[VNEG];
        y[P]    = y[V] * w[I] / va_system_base;
        y[VREF] = y[V];
        y[X]    = y[PREF];
        return 0;
      }

      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[V]    = true;
        tag[P]    = true;
        tag[VREF] = true;
        tag[X]    = true;
      }

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        const T voltage = w[VPOS] - w[VNEG];
        const T dv      = voltage - y[V];
        const T dp      = voltage * w[I] / va_system_base - y[P];
        const T error   = y[V] - y[VREF];

        // Use the converter ripple to estimate the slope of the power curve.
        f[V]    = -yp[V] + dv / Tp;
        f[P]    = -yp[P] + dp / Tp;
        f[VREF] = -yp[VREF] + Km * dp * dv / (dv * dv + Veps * Veps);
        f[X]    = -yp[X] + Ki * error;
        f[PREF] = -y[PREF] + y[X] + Kp * error;
      }

    private:
      enum : size_t
      {
        VPOS,
        VNEG,
        I,
      };

      enum : size_t
      {
        V,
        P,
        VREF,
        X,
        PREF,
      };
    };

    template <typename scalar_type, typename index_type>
    using Mppt = Controller<MpptData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

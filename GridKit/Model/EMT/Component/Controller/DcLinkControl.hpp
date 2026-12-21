/**
 * @file DcLinkControl.hpp
 * @brief DC-link voltage and reactive-power control of a grid converter.
 */

#pragma once

#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class DcLinkControlParameters : size_t
    {
      Kvp,
      Kvi,
      Kqp,
      Kqi,
      Imax,
    };

    enum class DcLinkControlInputs : size_t
    {
      vpos,
      vneg,
      vref,
      q,
      qref,
    };

    enum class DcLinkControlInternalVariables : size_t
    {
      xv,
      xq,
      ipcmd,
      iqcmd,
    };

    enum class DcLinkControlInitialValues : size_t
    {
      vpos,
      vneg,
      vref,
      q,
      qref,
      ipcmd,
      iqcmd,
    };

    using DcLinkControlManifest = ComponentManifest<DcLinkControlParameters, Utilities::EmptyEnum, DcLinkControlInputs, Utilities::EmptyEnum, DcLinkControlInternalVariables, DcLinkControlInitialValues>;

    inline constexpr DcLinkControlManifest DCLINKCONTROL_MANIFEST{
        .class_name     = "DcLinkControl",
        .description    = "DC-link voltage and reactive-power control",
        .parameters     = {{
            {DcLinkControlParameters::Kvp, "p.u./V", "K_{vp}", "Voltage proportional gain"},
            {DcLinkControlParameters::Kvi, "p.u./(V s)", "K_{vi}", "Voltage integral gain"},
            {DcLinkControlParameters::Kqp, "p.u.", "K_{qp}", "Reactive-power proportional gain"},
            {DcLinkControlParameters::Kqi, "p.u./s", "K_{qi}", "Reactive-power integral gain"},
            {DcLinkControlParameters::Imax, "p.u.", "I^{max}", "Current limit on the system base"},
        }},
        .buses          = {},
        .inputs         = {{
            {DcLinkControlInputs::vpos, "Positive DC voltage [V]"},
            {DcLinkControlInputs::vneg, "Negative DC voltage [V]"},
            {DcLinkControlInputs::vref, "DC-link voltage reference [V]"},
            {DcLinkControlInputs::q, "Reactive power into the network [var]"},
            {DcLinkControlInputs::qref, "Reactive-power order on the system base"},
        }},
        .outputs        = {},
        .variables      = {{
            {DcLinkControlInternalVariables::xv, "p.u.", "Voltage PI state"},
            {DcLinkControlInternalVariables::xq, "p.u.", "Reactive-power PI state"},
            {DcLinkControlInternalVariables::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlInternalVariables::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
        .initial_values = {{
            {DcLinkControlInitialValues::vpos, "V", "Positive DC voltage"},
            {DcLinkControlInitialValues::vneg, "V", "Negative DC voltage"},
            {DcLinkControlInitialValues::vref, "V", "DC-link voltage reference"},
            {DcLinkControlInitialValues::q, "var", "Reactive power into the network"},
            {DcLinkControlInitialValues::qref, "p.u.", "Reactive-power order on the system base"},
            {DcLinkControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
    };
    static_assert(DCLINKCONTROL_MANIFEST.complete());

    template <typename RealT, typename IdxT>
    struct DcLinkControlData
    {
      using Parameters        = DcLinkControlParameters;
      using Inputs            = DcLinkControlInputs;
      using InternalVariables = DcLinkControlInternalVariables;
      using InitialValues     = DcLinkControlInitialValues;
      std::map<InitialValues, InitialValue<RealT>> initial_values;

      static constexpr std::string_view CLASS_NAME = DCLINKCONTROL_MANIFEST.class_name;

      RealT Kvp{ZERO<RealT>};
      RealT Kvi{ZERO<RealT>};
      RealT Kqp{ZERO<RealT>};
      RealT Kqi{ZERO<RealT>};
      RealT Imax{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Kvp, &DcLinkControlData::Kvp},
                                             Parameter{Parameters::Kvi, &DcLinkControlData::Kvi},
                                             Parameter{Parameters::Kqp, &DcLinkControlData::Kqp},
                                             Parameter{Parameters::Kqi, &DcLinkControlData::Kqi},
                                             Parameter{Parameters::Imax, &DcLinkControlData::Imax}};

      void setDerivedParameters()
      {
      }

      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(std::isfinite(Kvp) && Kvp > ZERO<RealT>, "Kvp must be finite and positive");
        checks.check(std::isfinite(Kvi) && Kvi > ZERO<RealT>, "Kvi must be finite and positive");
        checks.check(std::isfinite(Kqp) && Kqp > ZERO<RealT>, "Kqp must be finite and positive");
        checks.check(std::isfinite(Kqi) && Kqi > ZERO<RealT>, "Kqi must be finite and positive");
        checks.check(std::isfinite(Imax) && Imax > ZERO<RealT>, "Imax must be finite and positive");
      }

      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        if (w[VREF] <= ZERO<RealT> || std::hypot(y[IPCMD], y[IQCMD]) > Imax)
        {
          return 1;
        }
        y[XV] = y[IPCMD];
        y[XQ] = y[IQCMD];
        return 0;
      }

      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[XV] = true;
        tag[XQ] = true;
      }

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Excess DC energy calls for more active current into the grid.
        const T ip    = y[XV] + Kvp * (w[VPOS] - w[VNEG] - w[VREF]);
        const T iq    = y[XQ] + Kqp * (w[QREF] - w[Q] / va_system_base);
        const T scale = std::sqrt(Math::max(ONE<RealT>, (ip * ip + iq * iq) / (Imax * Imax)));

        f[XV]    = -yp[XV] + Kvi / Kvp * (y[IPCMD] - y[XV]);
        f[XQ]    = -yp[XQ] + Kqi / Kqp * (y[IQCMD] - y[XQ]);
        f[IPCMD] = -y[IPCMD] + ip / scale;
        f[IQCMD] = -y[IQCMD] + iq / scale;
      }

    private:
      enum : size_t
      {
        VPOS,
        VNEG,
        VREF,
        Q,
        QREF,
      };

      enum : size_t
      {
        XV,
        XQ,
        IPCMD,
        IQCMD,
      };
    };

    template <typename scalar_type, typename index_type>
    using DcLinkControl = Controller<DcLinkControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

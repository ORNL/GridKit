/**
 * @file DcLinkControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT DC-link voltage and reactive-power control.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <array>
#include <cmath>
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
    /// Buses of a `DcLinkControl`
    enum class DcLinkControlBuses : size_t
    {
      vpos, ///< Positive rail of the DC link, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Parameters of a `DcLinkControl`
    enum class DcLinkControlParameters : size_t
    {
      Kvp,  ///< Voltage proportional gain [p.u./V]
      Kvi,  ///< Voltage integral gain [p.u./(V s)]
      Kqp,  ///< Reactive-power proportional gain [p.u.]
      Kqi,  ///< Reactive-power integral gain [p.u./s]
      Imax, ///< Current limit on the system base [p.u.]
    };

    /// Signal inputs of a `DcLinkControl`
    enum class DcLinkControlSignalInputs : size_t
    {
      vref, ///< DC-link voltage reference [V]
      q,    ///< Reactive power into the network [var]
      qref, ///< Reactive-power order on the system base [p.u.]
    };

    /// Signal outputs of a `DcLinkControl`
    enum class DcLinkControlSignalOutputs : size_t
    {
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Internal variables of a `DcLinkControl`
    enum class DcLinkControlInternalVariables : size_t
    {
      xv,    ///< Integral state of the voltage control [p.u.]
      xq,    ///< Integral state of the reactive-power control [p.u.]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Initial values of a `DcLinkControl`
    enum class DcLinkControlInitialValues : size_t
    {
      vref,  ///< DC-link voltage reference
      q,     ///< Reactive power into the network
      qref,  ///< Reactive-power order on the system base
      ipcmd, ///< Active-current order on the system base
      iqcmd, ///< Reactive-current order on the system base
    };

    /// Type of the manifest of a `DcLinkControl`
    using DcLinkControlManifest = ComponentManifest<DcLinkControlParameters, DcLinkControlBuses, DcLinkControlSignalInputs, DcLinkControlSignalOutputs, DcLinkControlInternalVariables, DcLinkControlInitialValues>;

    /// Units, symbols and descriptions of a `DcLinkControl`
    inline constexpr DcLinkControlManifest DCLINKCONTROL_MANIFEST{
        .class_name     = "DcLinkControl",
        .description    = "DC-link voltage and reactive-power control",
        .parameters     = {{
            {DcLinkControlParameters::Kvp, "p.u./V", "K_{\\mathrm{vp}}", "Voltage proportional gain"},
            {DcLinkControlParameters::Kvi, "p.u./(V s)", "K_{\\mathrm{vi}}", "Voltage integral gain"},
            {DcLinkControlParameters::Kqp, "p.u.", "K_{\\mathrm{qp}}", "Reactive-power proportional gain"},
            {DcLinkControlParameters::Kqi, "p.u./s", "K_{\\mathrm{qi}}", "Reactive-power integral gain"},
            {DcLinkControlParameters::Imax, "p.u.", "I^{\\max}", "Current limit on the system base"},
        }},
        .buses          = {{
            {DcLinkControlBuses::vpos, "Positive rail of the DC link, whose voltage is read"},
            {DcLinkControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {DcLinkControlSignalInputs::vref, "DC-link voltage reference [V]"},
            {DcLinkControlSignalInputs::q, "Reactive power into the network [var]"},
            {DcLinkControlSignalInputs::qref, "Reactive-power order on the system base"},
        }},
        .outputs        = {{
            {DcLinkControlSignalOutputs::ipcmd, "Active-current order on the system base"},
            {DcLinkControlSignalOutputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .monitors       = {{
            {DcLinkControlInternalVariables::xv, "p.u.", "Integral state of the voltage control"},
            {DcLinkControlInternalVariables::xq, "p.u.", "Integral state of the reactive-power control"},
            {DcLinkControlInternalVariables::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlInternalVariables::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
        .initial_values = {{
            {DcLinkControlInitialValues::vref, "V", "DC-link voltage reference"},
            {DcLinkControlInitialValues::q, "var", "Reactive power into the network"},
            {DcLinkControlInitialValues::qref, "p.u.", "Reactive-power order on the system base"},
            {DcLinkControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {DcLinkControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
        }},
    };

    static_assert(DCLINKCONTROL_MANIFEST.complete());

    /// DC-link voltage and reactive-power control, with the bus voltages and the signals in their EMT units
    template <typename RealT, typename IdxT>
    struct DcLinkControlData
    {
      using Parameters        = DcLinkControlParameters;
      using InternalVariables = DcLinkControlInternalVariables;
      using Buses             = DcLinkControlBuses;
      using SignalInputs      = DcLinkControlSignalInputs;
      using SignalOutputs     = DcLinkControlSignalOutputs;
      using InitialValues     = DcLinkControlInitialValues;

      static constexpr const auto& MANIFEST = DCLINKCONTROL_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{InternalVariables::ipcmd, InternalVariables::iqcmd};

      static constexpr std::array<IdxT, Utilities::enum_size<Buses>()> NUM_BUS_VARIABLES{1, 1};

      RealT Kvp{ZERO<RealT>};
      RealT Kvi{ZERO<RealT>};
      RealT Kqp{ZERO<RealT>};
      RealT Kqi{ZERO<RealT>};
      RealT Imax{ZERO<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::Kvp, &DcLinkControlData::Kvp},
                                             Parameter{Parameters::Kvi, &DcLinkControlData::Kvi},
                                             Parameter{Parameters::Kqp, &DcLinkControlData::Kqp},
                                             Parameter{Parameters::Kqi, &DcLinkControlData::Kqi},
                                             Parameter{Parameters::Imax, &DcLinkControlData::Imax}};

      /// No member is derived
      void setDerivedParameters()
      {
      }

      /// Check the parameters
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(Kvp > ZERO<RealT> && Kvi > ZERO<RealT>, "Kvp and Kvi must be positive");
        checks.check(Kqp > ZERO<RealT> && Kqi > ZERO<RealT>, "Kqp and Kqi must be positive");
        checks.check(Imax > ZERO<RealT>, "Imax must be positive");
      }

      /// Recover the integral states from the current orders at zero error
      int initialize(RealT* y, const RealT*, RealT, RealT) const
      {
        y[XV] = y[IPCMD];
        y[XQ] = y[IQCMD];
        return 0;
      }

      /// Tag the differential states of a `DcLinkControl`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[XV] = true;
        tag[XQ] = true;
      }

      /// Residuals of the controller, with the reactive power on the system base
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // A high DC voltage calls for more active current into the network
        const T ip = y[XV] + Kvp * (w[VPOS] - w[VNEG] - w[VREF]);
        const T iq = y[XQ] + Kqp * (w[QREF] - w[Q] / va_system_base);

        const T scale = std::sqrt(Math::max(ONE<RealT>, (ip * ip + iq * iq) / (Imax * Imax)));

        // The integral states follow the limited orders
        f[XV]    = -yp[XV] + Kvi / Kvp * (y[IPCMD] - y[XV]);
        f[XQ]    = -yp[XQ] + Kqi / Kqp * (y[IQCMD] - y[XQ]);
        f[IPCMD] = -y[IPCMD] + ip / scale;
        f[IQCMD] = -y[IQCMD] + iq / scale;
      }

    private:
      // Indices of the internal variables, in DcLinkControlInternalVariables order
      enum : size_t
      {
        XV    = static_cast<size_t>(InternalVariables::xv),
        XQ    = static_cast<size_t>(InternalVariables::xq),
        IPCMD = static_cast<size_t>(InternalVariables::ipcmd),
        IQCMD = static_cast<size_t>(InternalVariables::iqcmd),
      };

      // Offsets of the bus voltages, then of the signal inputs in DcLinkControlSignalInputs order
      enum : size_t
      {
        VPOS = static_cast<size_t>(Buses::vpos),
        VNEG = static_cast<size_t>(Buses::vneg),
        VREF = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::vref),
        Q    = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::q),
        QREF = Utilities::enum_size<Buses>() + static_cast<size_t>(SignalInputs::qref),
      };
    };

    /// DC-link voltage and reactive-power control
    template <typename scalar_type, typename index_type>
    using DcLinkControl = Controller<DcLinkControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

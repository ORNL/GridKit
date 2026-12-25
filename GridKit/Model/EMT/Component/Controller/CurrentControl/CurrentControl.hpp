/**
 * @file CurrentControl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT converter current control.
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
    /// Buses of a `CurrentControl`
    enum class CurrentControlBuses : size_t
    {
      vpos, ///< Positive rail of the DC link, whose voltage is read
      vneg, ///< Negative rail of the DC link, whose voltage is read
    };

    /// Parameters of a `CurrentControl`
    enum class CurrentControlParameters : size_t
    {
      V,    ///< Rated line-to-line RMS voltage [V]
      Kp,   ///< Proportional gain [ohm]
      Ki,   ///< Integral gain [ohm/s]
      L,    ///< Inductance whose coupling is canceled [H]
      C,    ///< Filter capacitance whose current is added to the orders [F]
      G,    ///< Filter conductance whose current is added to the orders [S]
      Tv,   ///< Voltage measurement time constant, or zero [s]
      Mmax, ///< Largest modulation signal
    };

    /// Signal inputs of a `CurrentControl`
    enum class CurrentControlSignalInputs : size_t
    {
      vdq,   ///< Voltages beyond the inductor, d then q [V]
      idq,   ///< Inductor currents, d then q [A]
      omega, ///< Angular frequency of the axes [rad/s]
      ipcmd, ///< Active-current order on the system base [p.u.]
      iqcmd, ///< Reactive-current order on the system base [p.u.]
    };

    /// Signal outputs of a `CurrentControl`
    enum class CurrentControlSignalOutputs : size_t
    {
      mdq, ///< Modulation signals, d then q
    };

    /// Internal variables of a `CurrentControl`
    enum class CurrentControlInternalVariables : size_t
    {
      xdq, ///< Integral states, d then q [V]
      vf,  ///< Measured voltages, d then q [V]
      mdq, ///< Modulation signals, d then q
    };

    /// Initial values of a `CurrentControl`
    enum class CurrentControlInitialValues : size_t
    {
      vdq,   ///< Voltages beyond the inductor, d then q
      idq,   ///< Inductor currents, d then q
      omega, ///< Angular frequency of the axes
      ipcmd, ///< Active-current order on the system base
      iqcmd, ///< Reactive-current order on the system base
      mdq,   ///< Modulation signals, d then q
    };

    /// Type of the manifest of a `CurrentControl`
    using CurrentControlManifest = ComponentManifest<CurrentControlParameters, CurrentControlBuses, CurrentControlSignalInputs, CurrentControlSignalOutputs, CurrentControlInternalVariables, CurrentControlInitialValues>;

    /// Units, symbols and descriptions of a `CurrentControl`
    inline constexpr CurrentControlManifest CURRENTCONTROL_MANIFEST{
        .class_name     = "CurrentControl",
        .description    = "Converter current control on the d and q axes",
        .parameters     = {{
            {CurrentControlParameters::V, "V", "V", "Rated line-to-line RMS voltage"},
            {CurrentControlParameters::Kp, "ohm", "K_P", "Proportional gain"},
            {CurrentControlParameters::Ki, "ohm/s", "K_I", "Integral gain"},
            {CurrentControlParameters::L, "H", "L", "Inductance whose coupling is canceled"},
            {CurrentControlParameters::C, "F", "C", "Filter capacitance whose current is added to the orders"},
            {CurrentControlParameters::G, "S", "G", "Filter conductance whose current is added to the orders"},
            {CurrentControlParameters::Tv, "s", "T_v", "Voltage measurement time constant, or zero"},
            {CurrentControlParameters::Mmax, "-", "M^{\\max}", "Largest modulation signal"},
        }},
        .buses          = {{
            {CurrentControlBuses::vpos, "Positive rail of the DC link, whose voltage is read"},
            {CurrentControlBuses::vneg, "Negative rail of the DC link, whose voltage is read"},
        }},
        .inputs         = {{
            {CurrentControlSignalInputs::vdq, "Voltages beyond the inductor, d then q [V]"},
            {CurrentControlSignalInputs::idq, "Inductor currents, d then q [A]"},
            {CurrentControlSignalInputs::omega, "Angular frequency of the axes [rad/s]"},
            {CurrentControlSignalInputs::ipcmd, "Active-current order on the system base"},
            {CurrentControlSignalInputs::iqcmd, "Reactive-current order on the system base"},
        }},
        .outputs        = {{
            {CurrentControlSignalOutputs::mdq, "Modulation signals, d then q"},
        }},
        .monitors       = {{
            {CurrentControlInternalVariables::xdq, "V", "Integral states, d then q"},
            {CurrentControlInternalVariables::vf, "V", "Measured voltages, d then q"},
            {CurrentControlInternalVariables::mdq, "-", "Modulation signals, d then q"},
        }},
        .initial_values = {{
            {CurrentControlInitialValues::vdq, "V", "Voltages beyond the inductor, d then q"},
            {CurrentControlInitialValues::idq, "A", "Inductor currents, d then q"},
            {CurrentControlInitialValues::omega, "rad/s", "Angular frequency of the axes"},
            {CurrentControlInitialValues::ipcmd, "p.u.", "Active-current order on the system base"},
            {CurrentControlInitialValues::iqcmd, "p.u.", "Reactive-current order on the system base"},
            {CurrentControlInitialValues::mdq, "-", "Modulation signals, d then q"},
        }},
    };

    static_assert(CURRENTCONTROL_MANIFEST.complete());

    /// Converter current control, with the bus voltages and the signals in their EMT units
    template <typename RealT, typename IdxT>
    struct CurrentControlData
    {
      using Parameters        = CurrentControlParameters;
      using InternalVariables = CurrentControlInternalVariables;
      using Buses             = CurrentControlBuses;
      using SignalInputs      = CurrentControlSignalInputs;
      using SignalOutputs     = CurrentControlSignalOutputs;
      using InitialValues     = CurrentControlInitialValues;

      static constexpr const auto& MANIFEST = CURRENTCONTROL_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{InternalVariables::mdq};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariables>()> NUM_INTERNAL_VARIABLES{2, 2, 2};
      static constexpr std::array<IdxT, Utilities::enum_size<Buses>()>             NUM_BUS_VARIABLES{1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputs>()>      NUM_INPUT_VARIABLES{2, 2, 1, 1, 1};

      RealT V{ZERO<RealT>};
      RealT Kp{ZERO<RealT>};
      RealT Ki{ZERO<RealT>};
      RealT L{ZERO<RealT>};
      RealT C{ZERO<RealT>};
      RealT G{ZERO<RealT>};
      RealT Tv{ZERO<RealT>};
      RealT Mmax{ONE<RealT>};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialValue(values, InitialValues::vdq, 2);
        requireInitialValue(values, InitialValues::idq, 2);
        requireInitialScalar(values, InitialValues::omega);
        requireInitialScalar(values, InitialValues::ipcmd);
        requireInitialScalar(values, InitialValues::iqcmd);
        requireInitialValue(values, InitialValues::mdq, 2);
      }

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::V, &CurrentControlData::V},
                                             Parameter{Parameters::Kp, &CurrentControlData::Kp},
                                             Parameter{Parameters::Ki, &CurrentControlData::Ki},
                                             Parameter{Parameters::L, &CurrentControlData::L},
                                             Parameter{Parameters::C, &CurrentControlData::C},
                                             Parameter{Parameters::G, &CurrentControlData::G},
                                             Parameter{Parameters::Tv, &CurrentControlData::Tv},
                                             Parameter{Parameters::Mmax, &CurrentControlData::Mmax}};

      /// No member is derived
      void setDerivedParameters()
      {
      }

      /// Check the parameters
      void verify(Model::ConfigurationChecks& checks) const
      {
        checks.check(V > ZERO<RealT>, "V must be positive");
        checks.check(Kp > ZERO<RealT> && Ki > ZERO<RealT>, "Kp and Ki must be positive");
        checks.check(L > ZERO<RealT>, "L must be positive");
        checks.check(C >= ZERO<RealT> && G >= ZERO<RealT> && Tv >= ZERO<RealT>, "C, G and Tv must be nonnegative");
        checks.check(Mmax > ZERO<RealT>, "Mmax must be positive");
      }

      /// Recover the integral states from the modulation signals at zero current error
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        const RealT half_dc = HALF<RealT> * (w[VPOS] - w[VNEG]);
        if (half_dc <= ZERO<RealT>)
        {
          return 1;
        }
        y[VFD] = w[VD];
        y[VFQ] = w[VQ];
        y[XD]  = half_dc * y[MD] - w[VD] + w[OMEGA] * L * w[IQ];
        y[XQ]  = half_dc * y[MQ] - w[VQ] - w[OMEGA] * L * w[ID];
        return 0;
      }

      /// Tag the integral states, and the measured voltages with a time constant
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[XD]  = true;
        tag[XQ]  = true;
        tag[VFD] = Tv > ZERO<RealT>;
        tag[VFQ] = Tv > ZERO<RealT>;
      }

      /// Tolerances of the voltages relative to `V`
      void setAbsoluteTolerance(RealT rel_tol, RealT* tol) const
      {
        tol[XD]  = rel_tol * V;
        tol[XQ]  = rel_tol * V;
        tol[VFD] = rel_tol * V;
        tol[VFQ] = rel_tol * V;
      }

      /// Residuals of the controller, with the current orders in amperes
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT, T* f) const
      {
        // Peak phase current of one per unit on the system base
        const RealT i_peak = std::sqrt(TWO<RealT> / THREE<RealT>) * va_system_base / V;

        const T vdc = w[VPOS] - w[VNEG];
        const T ed  = i_peak * w[IPCMD] + G * y[VFD] - w[OMEGA] * C * y[VFQ] - w[ID];
        const T eq  = -i_peak * w[IQCMD] + G * y[VFQ] + w[OMEGA] * C * y[VFD] - w[IQ];
        const T ud  = y[VFD] - w[OMEGA] * L * w[IQ] + Kp * ed + y[XD];
        const T uq  = y[VFQ] + w[OMEGA] * L * w[ID] + Kp * eq + y[XQ];

        // The voltage for which the modulation signals stay within `Mmax`
        const RealT m_scale = TWO<RealT> / Mmax;
        const T     v_mod   = std::sqrt(Math::max(vdc * vdc, m_scale * m_scale * (ud * ud + uq * uq)));
        const T     share   = vdc / v_mod;

        f[XD]  = -yp[XD] + Ki * (ed + ud * (share - ONE<RealT>) / Kp);
        f[XQ]  = -yp[XQ] + Ki * (eq + uq * (share - ONE<RealT>) / Kp);
        f[VFD] = -Tv * yp[VFD] - y[VFD] + w[VD];
        f[VFQ] = -Tv * yp[VFQ] - y[VFQ] + w[VQ];
        f[MD]  = -y[MD] + TWO<RealT> * ud / v_mod;
        f[MQ]  = -y[MQ] + TWO<RealT> * uq / v_mod;
      }

    private:
      // Indices of the internal variables, d then q, in CurrentControlInternalVariables order
      static constexpr IdxT XD  = 0;
      static constexpr IdxT XQ  = XD + 1;
      static constexpr IdxT VFD = XD + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariables::xdq)];
      static constexpr IdxT VFQ = VFD + 1;
      static constexpr IdxT MD  = VFD + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariables::vf)];
      static constexpr IdxT MQ  = MD + 1;

      // Offsets of the bus voltages, then of the signal inputs in CurrentControlSignalInputs order
      static constexpr IdxT VPOS  = 0;
      static constexpr IdxT VNEG  = VPOS + NUM_BUS_VARIABLES[static_cast<size_t>(Buses::vpos)];
      static constexpr IdxT VD    = VNEG + NUM_BUS_VARIABLES[static_cast<size_t>(Buses::vneg)];
      static constexpr IdxT VQ    = VD + 1;
      static constexpr IdxT ID    = VD + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::vdq)];
      static constexpr IdxT IQ    = ID + 1;
      static constexpr IdxT OMEGA = ID + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::idq)];
      static constexpr IdxT IPCMD = OMEGA + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::omega)];
      static constexpr IdxT IQCMD = IPCMD + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputs::ipcmd)];
    };

    /// Converter current control
    template <typename scalar_type, typename index_type>
    using CurrentControl = Controller<CurrentControlData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

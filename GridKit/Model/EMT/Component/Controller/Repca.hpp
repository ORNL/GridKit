/**
 * @file Repca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT renewable energy plant control.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Controller/REPCA`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <numbers>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Repca/Repca.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::RepcaInputs;
    using Model::Controller::RepcaInternalVariables;
    using Model::Controller::RepcaParameters;

    /// Ratings of a `Repca`
    enum class RepcaRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of a `Repca`
    enum class RepcaSignalOutputs : size_t
    {
      pext, ///< Active-power command on the system base [p.u.]
      qext, ///< Reactive-power command on the system base [p.u.]
    };

    /// Initial values of a `Repca`
    enum class RepcaInitialValues : size_t
    {
      v,       ///< Regulated voltage
      p,       ///< Active power into the network
      q,       ///< Reactive power into the network
      omega,   ///< Angular frequency
      vref,    ///< Voltage reference
      pref,    ///< Active-power reference
      qref,    ///< Reactive-power reference
      freqref, ///< Frequency reference
      pext,    ///< Active-power command
      qext,    ///< Reactive-power command
    };

    /// Type of the manifest of a `Repca`
    using RepcaManifest = ComponentManifest<RepcaParameters, Utilities::EmptyEnum, RepcaInputs, RepcaSignalOutputs, RepcaInternalVariables, RepcaInitialValues, RepcaRatings>;

    /// Units, symbols and descriptions of a `Repca`
    inline constexpr RepcaManifest REPCA_MANIFEST{
        .class_name     = "Repca",
        .description    = "Renewable energy plant control",
        .parameters     = {{
            {RepcaParameters::mva, "MVA", "S", "Three-phase device rating"},
            {RepcaParameters::VcompFlag, "-", "s_\\mathrm{comp}", "Voltage-compensation selector"},
            {RepcaParameters::RefFlag, "-", "s_\\mathrm{ref}", "Reactive-loop reference selector"},
            {RepcaParameters::Freqflag, "-", "s_\\mathrm{freq}", "Active-power output selector"},
            {RepcaParameters::Tfltr, "s", "T_\\mathrm{fltr}", "Voltage and reactive-power filter time constant"},
            {RepcaParameters::Vfrz, "p.u.", "V^\\mathrm{frz}", "Reactive-power PI freeze-voltage threshold"},
            {RepcaParameters::Rc, "p.u.", "R_c", "Line-drop compensation resistance"},
            {RepcaParameters::Xc, "p.u.", "X_c", "Line-drop compensation reactance"},
            {RepcaParameters::Kc, "p.u.", "K_c", "Reactive-current compensation gain"},
            {RepcaParameters::dbdlow, "p.u.", "D_\\mathrm{bd1}", "Lower reactive-loop deadband threshold"},
            {RepcaParameters::dbdupper, "p.u.", "D_\\mathrm{bd2}", "Upper reactive-loop deadband threshold"},
            {RepcaParameters::emax, "p.u.", "e^{\\max}", "Upper limit on the signed reactive-loop error"},
            {RepcaParameters::emin, "p.u.", "e^{\\min}", "Lower limit on the signed reactive-loop error"},
            {RepcaParameters::Kp, "p.u.", "K_\\mathrm{p}", "Reactive-power controller proportional gain"},
            {RepcaParameters::Ki, "p.u./s", "K_\\mathrm{i}", "Reactive-power controller integral gain"},
            {RepcaParameters::Qmax, "p.u.", "Q^{\\max}", "Maximum reactive-power command"},
            {RepcaParameters::Qmin, "p.u.", "Q^{\\min}", "Minimum reactive-power command"},
            {RepcaParameters::Tft, "s", "T_\\mathrm{ft}", "Reactive-command lead time constant"},
            {RepcaParameters::Tfv, "s", "T_\\mathrm{fv}", "Reactive-command lag time constant"},
            {RepcaParameters::Tp, "s", "T_\\mathrm{p}", "Active-power measurement filter time constant"},
            {RepcaParameters::fdbd1, "p.u.", "D_\\mathrm{bd1}^{f}", "Lower frequency-error deadband threshold"},
            {RepcaParameters::fdbd2, "p.u.", "D_\\mathrm{bd2}^{f}", "Upper frequency-error deadband threshold"},
            {RepcaParameters::Ddn, "p.u.", "D_\\mathrm{dn}", "Down-regulation gain for overfrequency"},
            {RepcaParameters::Dup, "p.u.", "D_\\mathrm{up}", "Up-regulation gain for underfrequency"},
            {RepcaParameters::femax, "p.u.", "e_P^{\\max}", "Upper limit on the signed active-power error"},
            {RepcaParameters::femin, "p.u.", "e_P^{\\min}", "Lower limit on the signed active-power error"},
            {RepcaParameters::Kpg, "p.u.", "K_\\mathrm{pg}", "Active-power controller proportional gain"},
            {RepcaParameters::Kig, "p.u./s", "K_\\mathrm{ig}", "Active-power controller integral gain"},
            {RepcaParameters::Pmax, "p.u.", "P^{\\max}", "Maximum active-power command"},
            {RepcaParameters::Pmin, "p.u.", "P^{\\min}", "Minimum active-power command"},
            {RepcaParameters::Tlag, "s", "T_\\mathrm{lag}", "Active-power command lag time constant"},
        }},
        .ratings        = {{
            {RepcaRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {RepcaInputs::v, "Regulated voltage [V]"},
            {RepcaInputs::p, "Active power into the network [W]"},
            {RepcaInputs::q, "Reactive power into the network [var]"},
            {RepcaInputs::omega, "Angular frequency [rad/s]"},
            {RepcaInputs::vref, "Voltage reference"},
            {RepcaInputs::pref, "Active-power reference on the system base"},
            {RepcaInputs::qref, "Reactive-power reference on the system base"},
            {RepcaInputs::freqref, "Frequency reference on the system frequency base"},
        }},
        .outputs        = {{
            {RepcaSignalOutputs::pext, "Active-power command on the system base"},
            {RepcaSignalOutputs::qext, "Reactive-power command on the system base"},
        }},
        .monitors       = {{
            {RepcaInternalVariables::vmeas, "p.u.", "Filtered regulated voltage"},
            {RepcaInternalVariables::qmeas, "p.u.", "Filtered reactive power"},
            {RepcaInternalVariables::xqpi, "p.u.", "Reactive-power PI state"},
            {RepcaInternalVariables::xqlag, "p.u.", "Reactive-command lead-lag state"},
            {RepcaInternalVariables::pmeas, "p.u.", "Filtered active power"},
            {RepcaInternalVariables::xppi, "p.u.", "Active-power PI state"},
            {RepcaInternalVariables::xplag, "p.u.", "Active-command lag state"},
            {RepcaInternalVariables::vldc, "p.u.", "Line-drop compensated voltage magnitude"},
            {RepcaInternalVariables::vdroop, "p.u.", "Reactive-droop compensated voltage"},
            {RepcaInternalVariables::vctrl, "p.u.", "Selected voltage measurement"},
            {RepcaInternalVariables::sfrz, "-", "Voltage-enable gate of the reactive-power PI"},
            {RepcaInternalVariables::erq, "p.u.", "Selected reactive-loop error"},
            {RepcaInternalVariables::erqdb, "p.u.", "Deadbanded reactive-loop error"},
            {RepcaInternalVariables::erqlim, "p.u.", "Limited reactive-loop error"},
            {RepcaInternalVariables::qpi, "p.u.", "Reactive-power PI output"},
            {RepcaInternalVariables::qext, "p.u.", "Reactive-power command on the system base"},
            {RepcaInternalVariables::ef, "p.u.", "Frequency error after the deadband"},
            {RepcaInternalVariables::ep, "p.u.", "Active-power control error"},
            {RepcaInternalVariables::eplim, "p.u.", "Limited active-power control error"},
            {RepcaInternalVariables::ppi, "p.u.", "Active-power PI output"},
            {RepcaInternalVariables::pext, "p.u.", "Active-power command on the system base"},
        }},
        .initial_values = {{
            {RepcaInitialValues::v, "V", "Regulated voltage"},
            {RepcaInitialValues::p, "W", "Active power into the network"},
            {RepcaInitialValues::q, "var", "Reactive power into the network"},
            {RepcaInitialValues::omega, "rad/s", "Angular frequency"},
            {RepcaInitialValues::vref, "p.u.", "Voltage reference"},
            {RepcaInitialValues::pref, "p.u.", "Active-power reference on the system base"},
            {RepcaInitialValues::qref, "p.u.", "Reactive-power reference on the system base"},
            {RepcaInitialValues::freqref, "p.u.", "Frequency reference on the system frequency base"},
            {RepcaInitialValues::pext, "p.u.", "Active-power command on the system base"},
            {RepcaInitialValues::qext, "p.u.", "Reactive-power command on the system base"},
        }},
    };

    static_assert(REPCA_MANIFEST.complete());

    /// `Repca` with the voltage in volts, the powers in watts and vars, the frequency in radians per second, and the power references and commands on the system base
    template <typename RealT, typename IdxT>
    struct RepcaData : Model::Controller::Repca<RealT>
    {
      using ControllerT   = Model::Controller::Repca<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = RepcaInputs;
      using SignalOutputs = RepcaSignalOutputs;
      using InitialValues = RepcaInitialValues;

      static constexpr const auto& MANIFEST = REPCA_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{RepcaInternalVariables::pext, RepcaInternalVariables::qext};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{RepcaRatings::V, &RepcaData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the control states from the measurements and the commands
      int initialize(RealT* y, const RealT* w, RealT va_system_base, RealT freq_system_base) const
      {
        const RealT power      = MEGA<RealT> * this->mva;
        const RealT rating     = power / va_system_base;
        const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base;
        const RealT v          = w[ControllerT::V_IN] / this->V;
        const RealT p          = w[ControllerT::P_IN] / power;
        const RealT q          = w[ControllerT::Q_IN] / power;

        const RealT i2         = (p * p + q * q) / Math::max(v * v, this->V_MINIMUM * this->V_MINIMUM);
        const RealT vldc2      = v * v - TWO<RealT> * (this->Rc * p + this->Xc * q) + (this->Rc * this->Rc + this->Xc * this->Xc) * i2;
        y[ControllerT::VLDC]   = std::sqrt(std::max(vldc2, ZERO<RealT>));
        y[ControllerT::VDROOP] = v + this->Kc * q;
        y[ControllerT::VCTRL]  = this->vcomp_on * y[ControllerT::VLDC] + this->vcomp_off * y[ControllerT::VDROOP];
        y[ControllerT::VMEAS]  = y[ControllerT::VCTRL];
        y[ControllerT::QMEAS]  = q;
        y[ControllerT::PMEAS]  = p;
        y[ControllerT::SFRZ]   = Math::above(v, this->Vfrz);

        y[ControllerT::ERQ]    = this->ref_on * (w[ControllerT::VREF] - y[ControllerT::VMEAS]) + this->ref_off * (w[ControllerT::QREF] / rating - q);
        y[ControllerT::ERQDB]  = Math::deadband2(y[ControllerT::ERQ], this->dbdlow, this->dbdupper);
        y[ControllerT::ERQLIM] = Math::clamp(y[ControllerT::ERQDB], this->emin, this->emax);
        y[ControllerT::QPI]    = y[ControllerT::QEXT] / rating;
        y[ControllerT::XQLAG]  = y[ControllerT::QPI];
        if (!invertClamp(y[ControllerT::QPI], this->Qmin, this->Qmax, y[ControllerT::XQPI]))
        {
          return 1;
        }
        y[ControllerT::XQPI] -= this->Kp * y[ControllerT::ERQLIM];

        y[ControllerT::EF]    = Math::deadband2(w[ControllerT::FREQREF] - w[ControllerT::OMEGA] / omega_base, this->fdbd1, this->fdbd2);
        y[ControllerT::EP]    = this->freq_on * (w[ControllerT::PREF] / rating - p + this->droop(y[ControllerT::EF], this->Ddn, this->Dup));
        y[ControllerT::EPLIM] = Math::clamp(y[ControllerT::EP], this->femin, this->femax);
        if (this->Freqflag)
        {
          y[ControllerT::PPI] = y[ControllerT::PEXT] / rating;
          if (!invertClamp(y[ControllerT::PPI], this->Pmin, this->Pmax, y[ControllerT::XPPI]))
          {
            return 1;
          }
          y[ControllerT::XPPI] -= this->Kpg * y[ControllerT::EPLIM];
        }
        else
        {
          y[ControllerT::PPI] = Math::clamp(this->Kpg * y[ControllerT::EPLIM], this->Pmin, this->Pmax);
        }
        y[ControllerT::XPLAG] = y[ControllerT::PPI];
        return 0;
      }

      /// Tag the differential states of `Repca`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VMEAS] = true;
        tag[ControllerT::QMEAS] = true;
        tag[ControllerT::XQPI]  = true;
        tag[ControllerT::XQLAG] = true;
        tag[ControllerT::PMEAS] = true;
        tag[ControllerT::XPPI]  = true;
        tag[ControllerT::XPLAG] = true;
      }

      /// Residuals of the controller, with the measurements, the references and the commands in per unit of its rating
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT va_system_base, RealT freq_system_base, T* f) const
      {
        // Rating [VA], and in per unit of the system base
        const RealT power      = MEGA<RealT> * this->mva;
        const RealT rating     = power / va_system_base;
        const RealT omega_base = TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base;

        std::array<T, Utilities::enum_size<RepcaInternalVariables>()> x;
        std::copy_n(y, x.size(), x.begin());
        x[ControllerT::QEXT] = y[ControllerT::QEXT] / rating;
        x[ControllerT::PEXT] = y[ControllerT::PEXT] / rating;

        const std::array<T, Utilities::enum_size<RepcaInputs>()> u{w[ControllerT::V_IN] / V, w[ControllerT::P_IN] / power, w[ControllerT::Q_IN] / power, w[ControllerT::OMEGA] / omega_base, w[ControllerT::VREF], w[ControllerT::PREF] / rating, w[ControllerT::QREF] / rating, w[ControllerT::FREQREF]};
        ControllerT::internalResidual(x.data(), yp, u.data(), f);
      }
    };

    /// Renewable energy plant control
    template <typename scalar_type, typename index_type>
    using Repca = Controller<RepcaData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit

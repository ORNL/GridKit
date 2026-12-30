/**
 * @file BridgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT two-level converter.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <array>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/Bridge/Bridge.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a two-level converter
     *
     * System sizes:
     * - Number of equations = 16
     * - Number of independent variables = 16
     */
    template <typename scalar_type, typename index_type>
    Bridge<scalar_type, index_type>::Bridge(const ModelDataT& data)
      : pwm_(Model::ParameterReader(data, "Bridge"))
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[BridgeBuses::bus]            = {.voltage = VA, .current = H_IGA};
      this->buses_[BridgeBuses::vpos]           = {.voltage = VPOS, .current = IPOS};
      this->buses_[BridgeBuses::vneg]           = {.voltage = VNEG, .current = INEG};
      this->inputs_[BridgeSignalInputs::theta]  = {THETA, 1};
      this->inputs_[BridgeSignalInputs::mdq]    = {MD, 2};
      this->outputs_[BridgeSignalOutputs::ig]   = {IGA, 3};
      this->outputs_[BridgeSignalOutputs::idq]  = {ID, 2};
      this->outputs_[BridgeSignalOutputs::vodq] = {VOD, 2};

      initializeParameters(data);
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Bridge<scalar_type, index_type>::~Bridge() = default;

    template <typename scalar_type, typename index_type>
    void Bridge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Bridge");

      Np_ = static_cast<RealT>(reader.readInteger(ParameterT::Np).value_or(1));
      Rs_ = reader.readReal(ParameterT::Rs).value_or(Rs_);
      Ls_ = reader.readReal(ParameterT::Ls).value_or(Ls_);
      C_  = reader.readReal(ParameterT::C).value_or(C_);
      G_  = reader.readReal(ParameterT::G).value_or(G_);
      Rd_ = reader.readReal(ParameterT::Rd).value_or(Rd_);
      Rg_ = reader.readReal(ParameterT::Rg).value_or(Rg_);
      Lg_ = reader.readReal(ParameterT::Lg).value_or(Lg_);

      if (!data.initial_values.empty())
      {
        theta_ = requireInitialReal(data, InitialValueT::theta);
        mdq_   = requireInitialReals(data, InitialValueT::mdq, 2);
        i_     = requireInitialValue(data, InitialValueT::i, 3);
        vo_    = requireInitialValue(data, InitialValueT::vo, 3);
        ig_    = requireInitialValue(data, InitialValueT::ig, 3);
        idq_   = requireInitialReals(data, InitialValueT::idq, 2);
        vodq_  = requireInitialReals(data, InitialValueT::vodq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bridge<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bridge");
      bus_ports_.verify(checks, {3, 1, 1});
      checks.check(Np_ > ZERO<RealT>, "Np must be positive");
      checks.check(Ls_ > ZERO<RealT> && Lg_ > ZERO<RealT> && C_ > ZERO<RealT>, "Ls, Lg and C must be positive");
      checks.check(Rs_ >= ZERO<RealT> && Rg_ >= ZERO<RealT> && Rd_ >= ZERO<RealT> && G_ >= ZERO<RealT>, "Rs, Rg, Rd and G must be nonnegative");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /// Initialize the slopes of the converter-side currents from the switching functions at the initial time.
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      if (this->initializeVariables(IA, 3, i_) != 0
          || this->initializeVariables(VOA, 3, vo_) != 0
          || this->initializeVariables(IGA, 3, ig_) != 0
          || this->initializeVariables(ID, 2, idq_) != 0
          || this->initializeVariables(VOD, 2, vodq_) != 0)
      {
        return 1;
      }

      const RealT vpos = bus_ports_[BridgeBuses::vpos].initialVoltage().values[0][0];
      const RealT vneg = bus_ports_[BridgeBuses::vneg].initialVoltage().values[0][0];

      auto* y  = y_.getData();
      auto* yp = yp_.getData();
      auto* w  = w_.getData();

      w[THETA] = theta_;
      w[MD]    = mdq_.values[0][0];
      w[MQ]    = mdq_.values[1][0];

      const auto m = inversePark(w + MD, theta_);
      pwm_.switching(m.data(), time_, y + SA);

      for (size_t phase = 0; phase < 3; ++phase)
      {
        const RealT pole = vneg + y[SA + phase] * (vpos - vneg);
        const RealT vf   = y[VOA + phase] + Rd_ * (y[IA + phase] - y[IGA + phase]);

        yp[IA + phase] = (pole - vf - Rs_ * y[IA + phase]) / Ls_;
      }

      return 0;
    }

    /// Set the tolerances of the currents and voltages from the system power base and the bus base voltage.
    template <typename scalar_type, typename index_type>
    int Bridge<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = bus_ports_[BridgeBuses::bus].baseVoltage();
      abs_tol_.setToConst(rel_tol * this->va_system_base_ / v_base);
      std::fill_n(abs_tol_.getData() + VOA, 3, rel_tol * v_base);
      std::fill_n(abs_tol_.getData() + SA, 3, rel_tol);
      std::fill_n(abs_tol_.getData() + VOD, 2, rel_tol * v_base);
      return 0;
    }

    /**
     * @brief Internal residual
     *
     * @tparam series Series of the modulation as a constant, none for the one that the carrier selects
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type, PwmSeries... series>
    [[gnu::always_inline]] inline int Bridge<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const auto                m = inversePark(w + MD, w[THETA]);
      std::array<value_type, 3> switching;
      pwm_.template switching<value_type, series...>(m.data(), time_, switching.data());

#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < 3; ++phase)
      {
        const value_type pole = w[VNEG] + y[SA + phase] * (w[VPOS] - w[VNEG]);
        const value_type vf   = y[VOA + phase] + Rd_ * (y[IA + phase] - y[IGA + phase]);

        f[IA + phase]  = -yp[IA + phase] + (pole - vf - Rs_ * y[IA + phase]) / Ls_;
        f[VOA + phase] = -yp[VOA + phase] + (y[IA + phase] - y[IGA + phase] - G_ * y[VOA + phase]) / C_;
        f[IGA + phase] = -yp[IGA + phase] + (vf - w[VA + phase] - Rg_ * y[IGA + phase]) / Lg_;
        f[SA + phase]  = -y[SA + phase] + switching[phase];
      }

      const auto [id, iq]   = park(y + IA, w[THETA]);
      const auto [vod, voq] = park(y + VOA, w[THETA]);

      f[ID]  = -y[ID] + id;
      f[IQ]  = -y[IQ] + iq;
      f[VOD] = -y[VOD] + vod;
      f[VOQ] = -y[VOQ] + voq;

      return 0;
    }

    /// Coupling residual, the grid-side currents of all converters and the rail currents of one
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int Bridge<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[H_IGA] = Np_ * y[IGA];
      h[H_IGB] = Np_ * y[IGB];
      h[H_IGC] = Np_ * y[IGC];
      h[IPOS]  = -(y[SA] * y[IA] + y[SB] * y[IB] + y[SC] * y[IC]);
      h[INEG]  = -((ONE<RealT> - y[SA]) * y[IA] + (ONE<RealT> - y[SB]) * y[IB] + (ONE<RealT> - y[SC]) * y[IC]);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Bridge<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Bridge<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, 3, [this](IdxT phase)
                    { return y_.getData()[IA + phase]; });
      monitor_->set(VariableT::vo, 3, [this](IdxT phase)
                    { return y_.getData()[VOA + phase]; });
      monitor_->set(VariableT::ig, 3, [this](IdxT phase)
                    { return y_.getData()[IGA + phase]; });
      monitor_->set(VariableT::s, 3, [this](IdxT phase)
                    { return y_.getData()[SA + phase]; });
      monitor_->set(VariableT::idq, 2, [this](IdxT axis)
                    { return y_.getData()[ID + axis]; });
      monitor_->set(VariableT::vodq, 2, [this](IdxT axis)
                    { return y_.getData()[VOD + axis]; });
    }
  } // namespace EMT
} // namespace GridKit

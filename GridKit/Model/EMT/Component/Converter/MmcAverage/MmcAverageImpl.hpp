/**
 * @file MmcAverageImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT modular multilevel converter with constant cell voltages.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverage.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a modular multilevel converter with constant cell voltages
     *
     * System sizes:
     * - Number of equations = 8
     * - Number of independent variables = 8
     */
    template <typename scalar_type, typename index_type>
    MmcAverage<scalar_type, index_type>::MmcAverage(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[MmcAverageBuses::bus]           = {.voltage = VA, .current = H_IA};
      this->buses_[MmcAverageBuses::vpos]          = {.voltage = VPOS, .current = IPOS};
      this->buses_[MmcAverageBuses::vneg]          = {.voltage = VNEG, .current = INEG};
      this->inputs_[MmcAverageSignalInputs::theta] = {THETA, 1};
      this->inputs_[MmcAverageSignalInputs::mdq]   = {MD, 2};
      this->inputs_[MmcAverageSignalInputs::ppv]   = {PPV, 1};
      this->inputs_[MmcAverageSignalInputs::pess]  = {PESS, 1};
      this->outputs_[MmcAverageSignalOutputs::i]   = {IA, 3};
      this->outputs_[MmcAverageSignalOutputs::idq] = {ID, 2};
      this->outputs_[MmcAverageSignalOutputs::vdq] = {VD, 2};

      initializeParameters(data);
      setDerivedParameters();
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    MmcAverage<scalar_type, index_type>::~MmcAverage() = default;

    template <typename scalar_type, typename index_type>
    void MmcAverage<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "MmcAverage");

      Varm_ = reader.readReal(ParameterT::Varm).value_or(Varm_);
      Ls_   = reader.readReal(ParameterT::Ls).value_or(Ls_);
      Rs_   = reader.readReal(ParameterT::Rs).value_or(Rs_);
      Lo_   = reader.readReal(ParameterT::Lo).value_or(Lo_);
      Ro_   = reader.readReal(ParameterT::Ro).value_or(Ro_);

      if (!data.initial_values.empty())
      {
        theta_ = requireInitialReal(data, InitialValueT::theta);
        mdq_   = requireInitialReals(data, InitialValueT::mdq, 2);
        ppv_   = requireInitialReal(data, InitialValueT::ppv);
        pess_  = requireInitialReal(data, InitialValueT::pess);
        i_     = requireInitialValue(data, InitialValueT::i, 3);
        idq_   = requireInitialReals(data, InitialValueT::idq, 2);
        vdq_   = requireInitialReals(data, InitialValueT::vdq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    void MmcAverage<scalar_type, index_type>::setDerivedParameters()
    {
      // The two arms of a leg are in parallel for the phase current
      L_ = Ls_ + HALF<RealT> * Lo_;
      R_ = Rs_ + HALF<RealT> * Ro_;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks MmcAverage<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("MmcAverage");
      bus_ports_.verify(checks, {3, 1, 1});
      checks.check(Varm_ > ZERO<RealT>, "Varm must be positive");
      checks.check(L_ > ZERO<RealT>, "Ls + Lo / 2 must be positive");
      checks.check(R_ >= ZERO<RealT>, "Rs + Ro / 2 must be nonnegative");
      return checks;
    }

    /// Initialize the rail current from the power of the legs.
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::initialize()
    {
      yp_.setToZero();
      if (this->initializeVariables(IA, 3, i_) != 0
          || this->initializeVariables(ID, 2, idq_) != 0
          || this->initializeVariables(VD, 2, vdq_) != 0)
      {
        return 1;
      }

      const RealT vdc = bus_ports_[MmcAverageBuses::vpos].initialVoltage().values[0][0] - bus_ports_[MmcAverageBuses::vneg].initialVoltage().values[0][0];
      if (vdc <= ZERO<RealT>)
      {
        Log::error() << "MmcAverage: the DC link requires a positive voltage\n";
        return 1;
      }

      auto* y = y_.getData();
      auto* w = w_.getData();

      w[THETA] = theta_;
      w[MD]    = mdq_.values[0][0];
      w[MQ]    = mdq_.values[1][0];
      w[PPV]   = ppv_;
      w[PESS]  = pess_;

      // Each leg voltage is relative to the midpoint of the rails.
      const auto  m  = inversePark(w + MD, theta_);
      const RealT ea = HALF<RealT> * Varm_ * m[0];
      const RealT eb = HALF<RealT> * Varm_ * m[1];
      const RealT ec = HALF<RealT> * Varm_ * m[2];

      const RealT p = HALF<RealT> * vdc * (y[IA] + y[IB] + y[IC]) + ea * y[IA] + eb * y[IB] + ec * y[IC];

      y[IDC] = (p - (ppv_ + pess_) * this->va_system_base_) / vdc;

      return 0;
    }

    /// Set the tolerances from the system power base and the bus base voltage, that of the rail current from the arm voltage.
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = bus_ports_[MmcAverageBuses::bus].baseVoltage();
      abs_tol_.setToConst(rel_tol * this->va_system_base_ / v_base);
      abs_tol_.getData()[IDC] = rel_tol * this->va_system_base_ / Varm_;
      std::fill_n(abs_tol_.getData() + VD, 2, rel_tol * v_base);
      return 0;
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int MmcAverage<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      // Each leg voltage is relative to the midpoint of the rails.
      const auto       m  = inversePark(w + MD, w[THETA]);
      const value_type ea = HALF<RealT> * Varm_ * m[0];
      const value_type eb = HALF<RealT> * Varm_ * m[1];
      const value_type ec = HALF<RealT> * Varm_ * m[2];

      const value_type midpoint = HALF<RealT> * (w[VPOS] + w[VNEG]);
      const value_type vdc      = w[VPOS] - w[VNEG];
      const value_type p        = HALF<RealT> * vdc * (y[IA] + y[IB] + y[IC]) + ea * y[IA] + eb * y[IB] + ec * y[IC];

      const auto [id, iq] = park(y + IA, w[THETA]);
      const auto [vd, vq] = park(w + VA, w[THETA]);

      f[IA]  = -yp[IA] + (midpoint + ea - w[VA] - R_ * y[IA]) / L_;
      f[IB]  = -yp[IB] + (midpoint + eb - w[VB] - R_ * y[IB]) / L_;
      f[IC]  = -yp[IC] + (midpoint + ec - w[VC] - R_ * y[IC]) / L_;
      f[IDC] = (-vdc * y[IDC] + p - (w[PPV] + w[PESS]) * this->va_system_base_) / Varm_;
      f[ID]  = -y[ID] + id;
      f[IQ]  = -y[IQ] + iq;
      f[VD]  = -y[VD] + vd;
      f[VQ]  = -y[VQ] + vq;

      return 0;
    }

    /// Coupling residual, the phase currents and the rail currents
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int MmcAverage<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[H_IA] = y[IA];
      h[H_IB] = y[IB];
      h[H_IC] = y[IC];
      h[IPOS] = -y[IDC];
      h[INEG] = y[IDC] - (y[IA] + y[IB] + y[IC]);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* MmcAverage<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void MmcAverage<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, 3, [this](IdxT phase)
                    { return y_.getData()[IA + phase]; });
      monitor_->set(VariableT::idc, [this]
                    { return y_.getData()[IDC]; });
      monitor_->set(VariableT::idq, 2, [this](IdxT axis)
                    { return y_.getData()[ID + axis]; });
      monitor_->set(VariableT::vdq, 2, [this](IdxT axis)
                    { return y_.getData()[VD + axis]; });
    }
  } // namespace EMT
} // namespace GridKit

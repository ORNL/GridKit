/**
 * @file MmcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT modular multilevel converter.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/Mmc.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a modular multilevel converter
     *
     * Grouped cells of a type have equal parameters, powers and initial
     * values, so one set of variables stands for all of them in an arm.
     *
     * System sizes, with C sets of cell variables and S of supply variables in each arm:
     * - Number of equations = 24 + 6 C + 24 S
     * - Number of independent variables = 24 + 6 C + 24 S
     */
    template <typename scalar_type, typename index_type>
    Mmc<scalar_type, index_type>::Mmc(const ModelDataT& data)
      : pwm_(Model::ParameterReader(data, "Mmc"))
    {
      initializeParameters(data);
      setDerivedParameters();

      vlow_offset_  = VC + ARMS * copies_.size();
      il_offset_    = vlow_offset_ + ARMS * num_supplies_;
      xo_offset_    = il_offset_ + ARMS * num_supplies_;
      xi_offset_    = xo_offset_ + ARMS * num_supplies_;
      size_         = xi_offset_ + ARMS * num_supplies_;
      this->w_size_ = PESS + 1;
      this->h_size_ = INEG + 1;

      this->buses_[MmcBuses::bus]           = {.voltage = V, .current = H_I};
      this->buses_[MmcBuses::vpos]          = {.voltage = VPOS, .current = IPOS};
      this->buses_[MmcBuses::vneg]          = {.voltage = VNEG, .current = INEG};
      this->inputs_[MmcSignalInputs::theta] = {THETA, 1};
      this->inputs_[MmcSignalInputs::mdq]   = {MD, 2};
      this->inputs_[MmcSignalInputs::ppv]   = {PPV, 1};
      this->inputs_[MmcSignalInputs::pess]  = {PESS, 1};
      this->outputs_[MmcSignalOutputs::i]   = {I, PHASES};
      this->outputs_[MmcSignalOutputs::idq] = {ID, 2};
      this->outputs_[MmcSignalOutputs::vdq] = {VD, 2};

      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Mmc<scalar_type, index_type>::~Mmc() = default;

    template <typename scalar_type, typename index_type>
    void Mmc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Mmc");

      Nnormal_ = reader.readInteger(ParameterT::Nnormal).value_or(Nnormal_);
      Npv_     = reader.readInteger(ParameterT::Npv).value_or(Npv_);
      Ness_    = reader.readInteger(ParameterT::Ness).value_or(Ness_);
      grouped_ = reader.readBool(ParameterT::grouped).value_or(grouped_);
      Vsm_     = reader.readReal(ParameterT::Vsm).value_or(Vsm_);
      Csm_     = reader.readReal(ParameterT::Csm).value_or(Csm_);
      Ls_      = reader.readReal(ParameterT::Ls).value_or(Ls_);
      Rs_      = reader.readReal(ParameterT::Rs).value_or(Rs_);
      Lo_      = reader.readReal(ParameterT::Lo).value_or(Lo_);
      Ro_      = reader.readReal(ParameterT::Ro).value_or(Ro_);
      Kcirc_   = reader.readReal(ParameterT::Kcirc).value_or(Kcirc_);
      Ke_      = reader.readReal(ParameterT::Ke).value_or(Ke_);
      Kb_      = reader.readReal(ParameterT::Kb).value_or(Kb_);
      Kbal_    = reader.readReal(ParameterT::Kbal).value_or(Kbal_);
      Vpv_     = reader.readReal(ParameterT::Vpv).value_or(Vpv_);
      Vess_    = reader.readReal(ParameterT::Vess).value_or(Vess_);
      Ress_    = reader.readReal(ParameterT::Ress).value_or(Ress_);
      Ldc_     = reader.readReal(ParameterT::Ldc).value_or(Ldc_);
      Cdc_     = reader.readReal(ParameterT::Cdc).value_or(Cdc_);
      Kdc_     = reader.readReal(ParameterT::Kdc).value_or(Kdc_);
      Kpv_     = reader.readReal(ParameterT::Kpv).value_or(Kpv_);
      Ti_      = reader.readReal(ParameterT::Ti).value_or(Ti_);
      Tv_      = reader.readReal(ParameterT::Tv).value_or(Tv_);

      if (!data.initial_values.empty())
      {
        theta_ = requireInitialReal(data, InitialValueT::theta);
        mdq_   = requireInitialReals(data, InitialValueT::mdq, 2);
        ppv_   = requireInitialReal(data, InitialValueT::ppv);
        pess_  = requireInitialReal(data, InitialValueT::pess);
        i_     = requireInitialValue(data, InitialValueT::i, PHASES);
        idq_   = requireInitialReals(data, InitialValueT::idq, 2);
        vdq_   = requireInitialReals(data, InitialValueT::vdq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    void Mmc<scalar_type, index_type>::setDerivedParameters()
    {
      if (grouped_)
      {
        copies_       = {static_cast<RealT>(Npv_), static_cast<RealT>(Ness_), static_cast<RealT>(Nnormal_)};
        num_pv_       = 1;
        num_supplies_ = 2;
      }
      else
      {
        copies_.assign(Npv_ + Ness_ + Nnormal_, ONE<RealT>);
        num_pv_       = Npv_;
        num_supplies_ = Npv_ + Ness_;
      }

      cells_     = static_cast<RealT>(Npv_ + Ness_ + Nnormal_);
      Varm_      = cells_ * Vsm_;
      pv_share_  = ONE<RealT> / static_cast<RealT>(ARMS * Npv_);
      ess_share_ = ONE<RealT> / static_cast<RealT>(ARMS * Ness_);

      // The two arms of a leg are in parallel for the phase current
      L_ = Ls_ + HALF<RealT> * Lo_;
      R_ = Rs_ + HALF<RealT> * Ro_;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Mmc<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Mmc");
      bus_ports_.verify(checks, {PHASES, 1, 1});
      checks.check(Npv_ > 0 && Ness_ > 0 && Nnormal_ > 0, "Nnormal, Npv and Ness must be positive");
      checks.check(Vsm_ > ZERO<RealT> && Csm_ > ZERO<RealT>, "Vsm and Csm must be positive");
      checks.check(Lo_ > ZERO<RealT> && Ls_ >= ZERO<RealT>, "Lo must be positive and Ls nonnegative");
      checks.check(Rs_ >= ZERO<RealT> && Ro_ >= ZERO<RealT>, "Rs and Ro must be nonnegative");
      checks.check(Kcirc_ > ZERO<RealT> && Ke_ > ZERO<RealT> && Kb_ > ZERO<RealT>, "Kcirc, Ke and Kb must be positive");
      checks.check(Kbal_ >= ZERO<RealT>, "Kbal must be nonnegative");
      checks.check(Vpv_ > ZERO<RealT> && Vpv_ < Vsm_, "Vpv must be between 0 and Vsm");
      checks.check(Vess_ > ZERO<RealT> && Vess_ < Vsm_, "Vess must be between 0 and Vsm");
      checks.check(Ress_ > ZERO<RealT> && Ldc_ > ZERO<RealT> && Cdc_ > ZERO<RealT>, "Ress, Ldc and Cdc must be positive");
      checks.check(Kdc_ > ZERO<RealT> && Kpv_ > ZERO<RealT>, "Kdc and Kpv must be positive");
      checks.check(Ti_ > ZERO<RealT> && Tv_ > ZERO<RealT>, "Ti and Tv must be positive");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Initialize each cell at its rated voltage, each supply at its
     *        power, and the circulating currents at the mean power of the legs.
     *
     * The arm currents charge and discharge the cells, so the slopes of the
     * cells, the supplies and the circulating currents follow from the
     * equations.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::initialize()
    {
      y_.setToZero();
      yp_.setToZero();
      if (this->initializeVariables(I, PHASES, i_) != 0
          || this->initializeVariables(ID, 2, idq_) != 0
          || this->initializeVariables(VD, 2, vdq_) != 0)
      {
        return 1;
      }

      const RealT vpos = bus_ports_[MmcBuses::vpos].initialVoltage().values[0][0];
      const RealT vneg = bus_ports_[MmcBuses::vneg].initialVoltage().values[0][0];
      if (vpos <= vneg)
      {
        Log::error() << "Mmc: the DC link requires a positive voltage\n";
        return 1;
      }

      // A storage cell supplies its power through its resistance
      const RealT ppv          = pv_share_ * ppv_ * this->va_system_base_;
      const RealT pess         = ess_share_ * pess_ * this->va_system_base_;
      const RealT half         = HALF<RealT> * Vess_;
      const RealT discriminant = half * half - Ress_ * pess;
      if (discriminant < ZERO<RealT>)
      {
        Log::error() << "Mmc: the resistance of the storage cells limits pess\n";
        return 1;
      }

      auto* y  = y_.getData();
      auto* yp = yp_.getData();
      auto* w  = w_.getData();
      auto* f  = f_.getData();

      w[VPOS]  = vpos;
      w[VNEG]  = vneg;
      w[THETA] = theta_;
      w[MD]    = mdq_.values[0][0];
      w[MQ]    = mdq_.values[1][0];
      w[PPV]   = ppv_;
      w[PESS]  = pess_;

      const RealT p = HALF<RealT> * Varm_ * THREE<RealT> / TWO<RealT> * (w[MD] * y[ID] + w[MQ] * y[IQ]);

      std::fill_n(y + IC, PHASES, (p - (ppv_ + pess_) * this->va_system_base_) / (THREE<RealT> * Varm_));
      std::fill_n(y + VAVG, ARMS, Vsm_);
      std::fill_n(y + VC, ARMS * copies_.size(), Vsm_);
      for (IdxT supply = 0; supply < ARMS * num_supplies_; ++supply)
      {
        RealT vlow = half + std::sqrt(discriminant);
        RealT il   = pess / vlow;
        if (supply % num_supplies_ < num_pv_)
        {
          vlow = Vpv_;
          il   = ppv / vlow;
        }
        y[vlow_offset_ + supply] = vlow;
        y[il_offset_ + supply]   = il;
        y[xo_offset_ + supply]   = il;
      }

      // At zero, the rows of the rail current and of the insertion fractions have their values
      evaluateInternalResidual(y, yp, w, f);
      y[IDC] = f[IDC];
      std::copy_n(f + N, ARMS, y + N);

      // At zero slope, the rows of the differential variables have their slopes
      evaluateInternalResidual(y, yp, w, f);
      std::copy_n(f + IC, PHASES, yp + IC);
      std::copy(f + IBAL, f + size_, yp + IBAL);

      return 0;
    }

    /**
     * @brief Set the tolerances from the system power base and the base voltage
     *        of the bus, those of the DC side from the arm and cell voltages.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base  = bus_ports_[MmcBuses::bus].baseVoltage();
      const RealT i_ac    = rel_tol * this->va_system_base_ / v_base;
      const RealT i_dc    = rel_tol * this->va_system_base_ / Varm_;
      auto*       abs_tol = abs_tol_.getData();

      abs_tol_.setToConst(rel_tol * Vsm_);
      std::fill_n(abs_tol + I, PHASES, i_ac);
      abs_tol[IDC] = i_dc;
      std::fill_n(abs_tol + ID, 2, i_ac);
      std::fill_n(abs_tol + VD, 2, rel_tol * v_base);
      std::fill_n(abs_tol + N, ARMS, rel_tol);
      std::fill_n(abs_tol + IC, PHASES, i_dc / static_cast<RealT>(PHASES));
      abs_tol[IBAL] = i_dc;
      std::fill_n(abs_tol + il_offset_, ARMS * num_supplies_, i_dc / static_cast<RealT>(ARMS));
      std::fill_n(abs_tol + xo_offset_, ARMS * num_supplies_, i_dc / static_cast<RealT>(ARMS));
      return 0;
    }

    /**
     * @brief Internal residual
     *
     * The projections on the d and q axes, the cells of each arm with their
     * supplies, and the legs with the controls inside the converter.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int Mmc<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type ppv  = w[PPV] * this->va_system_base_;
      const value_type pess = w[PESS] * this->va_system_base_;

      const auto [id, iq] = park(y + I, w[THETA]);
      const auto [vd, vq] = park(w + V, w[THETA]);

      f[ID] = -y[ID] + id;
      f[IQ] = -y[IQ] + iq;
      f[VD] = -y[VD] + vd;
      f[VQ] = -y[VQ] + vq;

      std::array<value_type, ARMS> varm;
      value_type                   spread{ZERO<RealT>};
      for (IdxT arm = 0; arm < ARMS; ++arm)
      {
        // Half of the phase current leaves the upper arm and enters the lower one
        const RealT      half = HALF<RealT> - static_cast<RealT>(arm % 2);
        const value_type iarm = y[IC + arm / 2] + half * y[I + arm / 2];
        const value_type bias = Kb_ / Vsm_ * std::tanh(SIGN_SLOPE * Varm_ / this->va_system_base_ * iarm);

        value_type sum{ZERO<RealT>};
        varm[arm] = ZERO<RealT>;
        for (IdxT k = 0; k < copies_.size(); ++k)
        {
          const IdxT        cell      = VC + arm * copies_.size() + k;
          const value_type& vc        = y[cell];
          const value_type  deviation = y[VAVG + arm] - vc;

          // Each of the two passes keeps the insertion fraction between 0 and 1
          const value_type shift  = std::tanh(bias * deviation);
          value_type       sigma  = y[N + arm];
          sigma                  += sigma * (ONE<RealT> - sigma) * shift;
          sigma                  += sigma * (ONE<RealT> - sigma) * shift;

          value_type isupply{ZERO<RealT>};
          if (k < num_supplies_)
          {
            const IdxT vlow = vlow_offset_ + arm * num_supplies_ + k;
            const IdxT il   = il_offset_ + arm * num_supplies_ + k;
            const IdxT xo   = xo_offset_ + arm * num_supplies_ + k;
            const IdxT xi   = xi_offset_ + arm * num_supplies_ + k;

            // A photovoltaic cell has a power source and a voltage control,
            // a storage cell a voltage behind a resistance and a power control
            value_type source;
            value_type error;
            if (k < num_pv_)
            {
              source = pv_share_ * ppv / Vpv_;
              error  = Kpv_ * (y[vlow] - Vpv_);
            }
            else
            {
              source = (Vess_ - y[vlow]) / Ress_;
              error  = (ess_share_ * pess - y[vlow] * y[il]) / Vess_;
            }

            // The pole voltage is within that of the cell
            const value_type vmax  = Math::max(vc, V_MIN);
            const value_type vpole = Math::clamp(y[vlow] - Kdc_ * (y[xo] + error - y[il]) - y[xi], ZERO<RealT>, vmax);
            const value_type m     = TWO<RealT> * vpole / vmax - ONE<RealT>;
            value_type       s;
            pwm_.switching(&m, time_, &s);

            isupply = s * y[il];

            f[vlow] = -yp[vlow] + (source - y[il]) / Cdc_;
            f[il]   = -yp[il] + (y[vlow] - s * vc) / Ldc_;
            f[xo]   = -yp[xo] + error / Tv_;
            f[xi]   = -yp[xi] + (y[vlow] - vpole - y[xi]) / Ti_;
          }

          f[cell]    = -yp[cell] + (sigma * iarm + isupply) / Csm_;
          sum       += copies_[k] * vc;
          spread    += copies_[k] * deviation * deviation;
          varm[arm] += copies_[k] * sigma * vc;
        }
        f[VAVG + arm] = -y[VAVG + arm] + sum / cells_;
      }

      const RealT      omega    = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      const value_type vdc      = w[VPOS] - w[VNEG];
      const value_type midpoint = HALF<RealT> * (w[VPOS] + w[VNEG]);

      // Circulating current that supplies the power of the legs, less that of the cells
      const value_type p     = HALF<RealT> * Varm_ * THREE<RealT> / TWO<RealT> * (w[MD] * id + w[MQ] * iq);
      const value_type icirc = (p - ppv - pess) / (THREE<RealT> * Varm_);

      f[IDC] = -y[IDC];
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        const IdxT        upper = 2 * phase;
        const IdxT        lower = upper + 1;
        const value_type& ic    = y[IC + phase];
        const value_type& vu    = y[VAVG + upper];
        const value_type& vl    = y[VAVG + lower];

        f[I + phase]   = -yp[I + phase] + (midpoint + HALF<RealT> * (varm[lower] - varm[upper]) - w[V + phase] - R_ * y[I + phase]) / L_;
        f[IC + phase]  = -yp[IC + phase] + (HALF<RealT> * (vdc - varm[upper] - varm[lower]) - Ro_ * ic) / Lo_;
        f[IDC]        += ic + HALF<RealT> * y[I + phase];

        // The circulating current regulates the energy of the leg and of each arm, and balances the cells
        const value_type angle      = w[THETA] + GAMMA[phase];
        const value_type m          = w[MD] * std::cos(angle) - w[MQ] * std::sin(angle);
        const value_type quadrature = w[MD] * std::sin(angle) + w[MQ] * std::cos(angle);
        const value_type order      = icirc + y[IBAL] * quadrature + Ke_ * (Vsm_ - HALF<RealT> * (vu + vl) + m * (vu - vl));
        const value_type common     = HALF<RealT> * vdc - Ro_ * order - omega * Lo_ * y[IBAL] * m + Kcirc_ * (ic - order);

        // An arm inserts between none and all of its cells
        const value_type vu_min = Math::max(vu, V_MIN);
        const value_type vl_min = Math::max(vl, V_MIN);
        f[N + upper]            = (-varm[upper] + vu_min * Math::clamp((common - HALF<RealT> * Varm_ * m) / vu_min, ZERO<RealT>, cells_)) / Varm_;
        f[N + lower]            = (-varm[lower] + vl_min * Math::clamp((common + HALF<RealT> * Varm_ * m) / vl_min, ZERO<RealT>, cells_)) / Varm_;
      }

      // The balancing current follows the root mean square of the deviations, within the current of the system base
      const RealT      vmin  = SPREAD_MIN * Vsm_;
      const RealT      ibase = this->va_system_base_ / Varm_;
      const value_type rms   = std::sqrt(spread / (static_cast<RealT>(ARMS) * cells_) + vmin * vmin) - vmin;

      f[IBAL] = -yp[IBAL] + this->freq_system_base_ * (ibase * std::tanh(Kbal_ * rms / ibase) - y[IBAL]);

      return 0;
    }

    /// Coupling residual, the phase currents and the rail currents
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int Mmc<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[IPOS] = -y[IDC];
      h[INEG] = y[IDC];
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        h[H_I + phase]  = y[I + phase];
        h[INEG]        -= y[I + phase];
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Mmc<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Mmc<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, PHASES, [this](IdxT phase)
                    { return y_.getData()[I + phase]; });
      monitor_->set(VariableT::idc, [this]
                    { return y_.getData()[IDC]; });
      monitor_->set(VariableT::idq, 2, [this](IdxT axis)
                    { return y_.getData()[ID + axis]; });
      monitor_->set(VariableT::vdq, 2, [this](IdxT axis)
                    { return y_.getData()[VD + axis]; });
      monitor_->set(VariableT::n, ARMS, [this](IdxT arm)
                    { return y_.getData()[N + arm]; });
      monitor_->set(VariableT::ic, PHASES, [this](IdxT leg)
                    { return y_.getData()[IC + leg]; });
      monitor_->set(VariableT::vavg, ARMS, [this](IdxT arm)
                    { return y_.getData()[VAVG + arm]; });
      monitor_->set(VariableT::ibal, [this]
                    { return y_.getData()[IBAL]; });
      monitor_->set(VariableT::vc, ARMS * copies_.size(), [this](IdxT cell)
                    { return y_.getData()[VC + cell]; });
      monitor_->set(VariableT::vlow, ARMS * num_supplies_, [this](IdxT supply)
                    { return y_.getData()[vlow_offset_ + supply]; });
      monitor_->set(VariableT::il, ARMS * num_supplies_, [this](IdxT supply)
                    { return y_.getData()[il_offset_ + supply]; });
    }
  } // namespace EMT
} // namespace GridKit

/**
 * @file MmcImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT modular multilevel converter.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/Mmc.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a converter, and size the variables of its cells.
     *
     * Grouped cells of a type have equal parameters, orders and initial
     * values, so one set of variables stands for all of them in an arm.
     *
     * @param[in] data Cells, arms and control parameters.
     *
     * @throws std::bad_alloc if the number of copies cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    Mmc<scalar_type, index_type>::Mmc(const ModelDataT& data)
      : data_(data),
        num_cells_(data.Npv + data.Ness + data.Nnormal),
        num_pv_(data.Npv),
        num_supplies_(data.Npv + data.Ness),
        varm_(data.Vsm * static_cast<RealT>(num_cells_)),
        R_(data.Rs + HALF<RealT> * data.Ro),
        L_(data.Ls + HALF<RealT> * data.Lo),
        pv_share_(ONE<RealT> / static_cast<RealT>(ARMS * data.Npv)),
        ess_share_(ONE<RealT> / static_cast<RealT>(ARMS * data.Ness)),
        pwm_(data.pwm)
    {
      std::vector<RealT> copies(num_cells_, ONE<RealT>);
      if (data.grouped)
      {
        num_pv_       = 1;
        num_supplies_ = 2;
        copies        = {static_cast<RealT>(data.Npv), static_cast<RealT>(data.Ness), static_cast<RealT>(data.Nnormal)};
      }
      if (copies_.resize(copies.size()) != 0)
      {
        throw std::bad_alloc{};
      }
      std::ranges::copy(copies, copies_.getData());

      const IdxT cells    = ARMS * copies_.getSize();
      const IdxT supplies = ARMS * num_supplies_;
      this->setLayout({PHASES, 1, AXES, AXES, ARMS, PHASES, ARMS, 1, cells, supplies, supplies, supplies, supplies}, {PHASES, 1, 1}, {1, AXES, 1, 1});
      vlow_offset_ = this->offset(InternalVariablesT::vlow);
      il_offset_   = this->offset(InternalVariablesT::il);
      xo_offset_   = this->offset(InternalVariablesT::xo);
      xi_offset_   = this->offset(InternalVariablesT::xi);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Mmc<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
      this->setMonitor(MonitorableVariablesT::idc, InternalVariablesT::idc);
      this->setMonitor(MonitorableVariablesT::idq, InternalVariablesT::idq);
      this->setMonitor(MonitorableVariablesT::vdq, InternalVariablesT::vdq);
      this->setMonitor(MonitorableVariablesT::n, InternalVariablesT::n);
      this->setMonitor(MonitorableVariablesT::ic, InternalVariablesT::ic);
      this->setMonitor(MonitorableVariablesT::vavg, InternalVariablesT::vavg);
      this->setMonitor(MonitorableVariablesT::ibal, InternalVariablesT::ibal);
      this->setMonitor(MonitorableVariablesT::vc, InternalVariablesT::vc);
      this->setMonitor(MonitorableVariablesT::vlow, InternalVariablesT::vlow);
      this->setMonitor(MonitorableVariablesT::il, InternalVariablesT::il);
    }

    template <typename scalar_type, typename index_type>
    void Mmc<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      const auto& mdq     = requireInitialValue(data, InitialValues::mdq, mdq_.size()).values;
      theta_              = requireInitialScalar(data, InitialValues::theta);
      mdq_                = {mdq[0].real(), mdq[1].real()};
      ppv_                = requireInitialScalar(data, InitialValues::ppv);
      pess_               = requireInitialScalar(data, InitialValues::pess);
      i_                  = requireInitialValue(data, InitialValues::i, PHASES);
    }

    /**
     * @brief Check the cells, the arms, the gains, the supplies and their modulation.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Mmc<scalar_type, index_type>::verify() const
    {
      const auto& d = data_;

      Model::ConfigurationChecks checks("Mmc");
      checks.check(d.Npv > 0 && d.Ness > 0 && d.Nnormal > 0, "Nnormal, Npv and Ness must be positive");
      checks.check(d.Vsm > ZERO<RealT> && d.Csm > ZERO<RealT>, "Vsm and Csm must be positive");
      checks.check(d.Lo > ZERO<RealT> && d.Ls >= ZERO<RealT>, "Lo must be positive and Ls nonnegative");
      checks.check(d.Rs >= ZERO<RealT> && d.Ro >= ZERO<RealT>, "Rs and Ro must be nonnegative");
      checks.check(d.Kcirc > ZERO<RealT> && d.Ke > ZERO<RealT> && d.Kb > ZERO<RealT>, "Kcirc, Ke and Kb must be positive");
      checks.check(d.Kbal >= ZERO<RealT>, "Kbal must be nonnegative");
      checks.check(d.Vpv > ZERO<RealT> && d.Vpv < d.Vsm, "Vpv must be between zero and Vsm");
      checks.check(d.Vess > ZERO<RealT> && d.Vess < d.Vsm, "Vess must be between zero and Vsm");
      checks.check(d.Ress > ZERO<RealT> && d.Ldc > ZERO<RealT> && d.Cdc > ZERO<RealT>, "Ress, Ldc and Cdc must be positive");
      checks.check(d.Kdc > ZERO<RealT> && d.Kpv > ZERO<RealT>, "Kdc and Kpv must be positive");
      checks.check(d.Ti > ZERO<RealT> && d.Tv > ZERO<RealT>, "Ti and Tv must be positive");
      const auto pwm_checks = pwm_.verify();
      for (const auto& error : pwm_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Set each cell to its rated voltage and its supply to its power,
     *        and the circulating currents to the mean power of the legs.
     *
     * The slopes of the circulating currents and of the cells follow from the
     * equations, since the arm currents charge and discharge the cells.
     *
     * @return 0 on success, 1 if the DC link has no voltage or the storage
     *         cannot supply `pess`.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::initialize()
    {
      const auto& bus  = this->connectedBus(BusesT::bus).initialVoltage();
      const RealT vpos = this->connectedBus(BusesT::vpos).initialVoltage().values[0].real();
      const RealT vneg = this->connectedBus(BusesT::vneg).initialVoltage().values[0].real();
      const RealT ppv  = pv_share_ * ppv_ * this->va_system_base_;
      const RealT pess = ess_share_ * pess_ * this->va_system_base_;

      // Input voltage of a storage cell that supplies `pess` through its resistance
      const RealT discriminant = data_.Vess * data_.Vess - FOUR * data_.Ress * pess;
      if (vpos <= vneg || discriminant < ZERO<RealT>)
      {
        Log::error() << this->id() << ": the DC link requires a positive voltage, and the storage limits pess\n";
        return 1;
      }
      const RealT vess = HALF<RealT> * (data_.Vess + std::sqrt(discriminant));
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0)
      {
        return 1;
      }

      std::vector<RealT> w(PESS + 1);
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        w[BUS + phase] = bus.values[phase].real();
      }
      w[VPOS]    = vpos;
      w[VNEG]    = vneg;
      w[THETA]   = theta_;
      w[MDQ]     = mdq_[0];
      w[MDQ + 1] = mdq_[1];
      w[PPV]     = ppv_;
      w[PESS]    = pess_;

      auto*       y     = this->y_.getData();
      auto*       yp    = this->yp_.getData();
      const auto  idq   = park(y + I, theta_);
      const auto  vdq   = park(w.data() + BUS, theta_);
      const RealT power = HALF<RealT> * varm_ * THREE<RealT> / TWO<RealT> * (mdq_[0] * idq.d + mdq_[1] * idq.q);
      const RealT ic    = (power - (ppv_ + pess_) * this->va_system_base_) / (THREE<RealT> * varm_);
      y[IDC]            = THREE<RealT> * ic;
      y[ID]             = idq.d;
      y[IQ]             = idq.q;
      y[VD]             = vdq.d;
      y[VQ]             = vdq.q;
      std::ranges::fill(this->y(InternalVariablesT::ic), ic);
      std::ranges::fill(this->y(InternalVariablesT::vavg), data_.Vsm);
      std::ranges::fill(this->y(InternalVariablesT::vc), data_.Vsm);
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        const RealT angle    = theta_ + GAMMA[phase];
        const RealT m        = mdq_[0] * std::cos(angle) - mdq_[1] * std::sin(angle);
        const RealT common   = (HALF<RealT> * (vpos - vneg) - data_.Ro * ic) / varm_;
        y[N + 2 * phase]     = common - HALF<RealT> * m;
        y[N + 2 * phase + 1] = common + HALF<RealT> * m;
      }
      for (IdxT supply = 0; supply < ARMS * num_supplies_; ++supply)
      {
        RealT v = vess;
        RealT p = pess;
        if (supply % num_supplies_ < num_pv_)
        {
          v = data_.Vpv;
          p = ppv;
        }
        y[vlow_offset_ + supply] = v;
        y[il_offset_ + supply]   = p / v;
        y[xo_offset_ + supply]   = p / v;
      }

      // The residuals at zero slope are the slopes
      std::vector<RealT> f(this->size());
      internalResidual<RealT>(y, yp, w.data(), nullptr, f.data());
      std::copy(f.begin() + IC, f.begin() + VAVG, yp + IC);
      std::copy(f.begin() + IBAL, f.end(), yp + IBAL);
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto* y     = this->y_.getData();
      const auto* yp    = this->yp_.getData();
      const auto& bus   = this->connectedBus(BusesT::bus);
      const IdxT  first = this->residualIndex(InternalVariablesT::i);
      const IdxT  vneg  = this->connectedBus(BusesT::vneg).balance();
      for (IdxT variable = 0; variable < this->size(); ++variable)
      {
        state[first + variable].scale = std::abs(y[variable]) + std::abs(yp[variable]);
      }
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        state[first + I + phase].scale = varm_ / L_;
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
        state[vneg].addCurrent(-i_.values[phase], i_.omega);
      }
      state[this->connectedBus(BusesT::vpos).balance()].addCurrent(-y[IDC], ZERO<RealT>);
      state[vneg].addCurrent(y[IDC], ZERO<RealT>);
      return 0;
    }

    /// Tag every variable but `idc`, `idq`, `vdq`, `n` and `vavg` as differential.
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::tagDifferentiable()
    {
      const auto tag = this->tag_.begin();
      std::fill(tag + I, tag + IDC, true);
      std::fill(tag + IC, tag + VAVG, true);
      std::fill(tag + IBAL, this->tag_.end(), true);
      return 0;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage of the bus on the AC side and over the
     *        arm voltage on the DC side, and the voltage tolerances to
     *        `rel_tol` times the base voltage of the bus or the cell voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this converter.
     */
    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      const RealT i_ac   = rel_tol * this->va_system_base_ / v_base;
      const RealT i_dc   = rel_tol * this->va_system_base_ / varm_;
      const auto  set    = [this](InternalVariablesT variable, RealT tolerance)
      {
        std::ranges::fill(this->absoluteTolerance(variable), tolerance);
      };
      set(InternalVariablesT::i, i_ac);
      set(InternalVariablesT::idc, i_dc);
      set(InternalVariablesT::idq, i_ac);
      set(InternalVariablesT::vdq, rel_tol * v_base);
      set(InternalVariablesT::n, rel_tol);
      set(InternalVariablesT::ic, i_dc / static_cast<RealT>(PHASES));
      set(InternalVariablesT::vavg, rel_tol * data_.Vsm);
      set(InternalVariablesT::ibal, i_dc);
      set(InternalVariablesT::vc, rel_tol * data_.Vsm);
      set(InternalVariablesT::vlow, rel_tol * data_.Vsm);
      set(InternalVariablesT::il, i_dc / static_cast<RealT>(ARMS));
      set(InternalVariablesT::xo, i_dc / static_cast<RealT>(ARMS));
      set(InternalVariablesT::xi, rel_tol * data_.Vsm);
      return 0;
    }

    /**
     * @brief Current source at the power of the array, and the voltage control
     *        of a photovoltaic cell.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] v Input voltage of the supply [V].
     * @param[in] ppv Photovoltaic power into the cells of the converter [W].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    typename Mmc<scalar_type, index_type>::template Input<T>
    Mmc<scalar_type, index_type>::photovoltaic(const T& v, const T& ppv) const
    {
      return {pv_share_ * ppv / data_.Vpv, data_.Kpv * (v - data_.Vpv)};
    }

    /**
     * @brief Voltage behind a resistance, and the power control of a storage cell.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] v Input voltage of the supply [V].
     * @param[in] i Inductor current of the supply [A].
     * @param[in] pess Storage power into the cells of the converter [W].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    typename Mmc<scalar_type, index_type>::template Input<T>
    Mmc<scalar_type, index_type>::storage(const T& v, const T& i, const T& pess) const
    {
      return {(data_.Vess - v) / data_.Ress, (ess_share_ * pess - v * i) / data_.Vess};
    }

    /**
     * @brief Write the residuals of a cell supply.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] supply Number of the supply, arm by arm.
     * @param[in] input Source and control error of its input.
     * @param[in] vc Voltage of its cell [V].
     * @param[in] y,yp Internal values and derivatives.
     * @param[in,out] f Internal residuals.
     * @return Current into the cell [A].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    T Mmc<scalar_type, index_type>::supplyCurrent(IdxT supply, const Input<T>& input, const T& vc, const T* y, const T* yp, T* f) const
    {
      const IdxT vlow = vlow_offset_ + supply;
      const IdxT il   = il_offset_ + supply;
      const IdxT xo   = xo_offset_ + supply;
      const IdxT xi   = xi_offset_ + supply;

      const T order = y[xo] + input.error;
      const T drop  = data_.Kdc * (order - y[il]) + y[xi];
      const T vmax  = Math::max(vc, V_MIN);
      const T pole  = Math::clamp(y[vlow] - drop, ZERO<RealT>, vmax);
      const T m     = TWO<RealT> * pole / vmax - ONE<RealT>;
      T       s;
      pwm_.switching(&m, this->time(), &s);

      f[vlow] = -yp[vlow] + (input.source - y[il]) / data_.Cdc;
      f[il]   = -yp[il] + (y[vlow] - s * vc) / data_.Ldc;
      f[xo]   = -yp[xo] + input.error / data_.Tv;
      f[xi]   = -yp[xi] + (y[vlow] - pole - y[xi]) / data_.Ti;
      return s * y[il];
    }

    /**
     * @brief Write the residuals of the cells of an arm and of their mean voltage.
     *
     * Each cell inserts the fraction of the arm, moved toward the low cells
     * while the arm current charges them and toward the high cells while it
     * discharges them.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] arm Number of the arm.
     * @param[in] current Arm current into its cells [A].
     * @param[in] y,yp Internal values and derivatives.
     * @param[in] w External values.
     * @param[in,out] spread Sum of the squared voltage deviations of the cells [V^2].
     * @param[in,out] f Internal residuals.
     * @return Voltage of the arm [V].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    T Mmc<scalar_type, index_type>::armVoltage(size_t arm, const T& current, const T* y, const T* yp, const T* w, T& spread, T* f) const
    {
      const T bias = data_.Kb / data_.Vsm * std::tanh(SIGN_SLOPE * varm_ / this->va_system_base_ * current);
      T       sum{ZERO<RealT>};
      T       voltage{ZERO<RealT>};

      const RealT* copies = copies_.getData();
      const IdxT   cells  = copies_.getSize();
      for (IdxT k = 0; k < cells; ++k)
      {
        const IdxT cell      = VC + arm * cells + k;
        const IdxT supply    = arm * num_supplies_ + k;
        const T    deviation = y[VAVG + arm] - y[cell];

        // Each of the two passes keeps the fraction between 0 and 1
        const T shift  = std::tanh(bias * deviation);
        T       s      = y[N + arm];
        s             += s * (ONE<RealT> - s) * shift;
        s             += s * (ONE<RealT> - s) * shift;

        T supplied{ZERO<RealT>};
        if (k < num_pv_)
        {
          const T ppv = w[PPV] * this->va_system_base_;
          supplied    = supplyCurrent(supply, photovoltaic(y[vlow_offset_ + supply], ppv), y[cell], y, yp, f);
        }
        else if (k < num_supplies_)
        {
          const T pess = w[PESS] * this->va_system_base_;
          supplied     = supplyCurrent(supply, storage(y[vlow_offset_ + supply], y[il_offset_ + supply], pess), y[cell], y, yp, f);
        }

        f[cell]  = -yp[cell] + (s * current + supplied) / data_.Csm;
        sum     += copies[k] * y[cell];
        spread  += copies[k] * deviation * deviation;
        voltage += copies[k] * s * y[cell];
      }
      f[VAVG + arm] = -y[VAVG + arm] + sum / static_cast<RealT>(num_cells_);
      return voltage;
    }

    /**
     * @brief Write the residuals of the legs, their arms and the controls
     *        inside the converter.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in MmcInternalVariables order.
     * @param[in] w Bus voltages, phases a, b and c, the positive and the
     *              negative rail, then `theta`, `mdq`, `ppv` and `pess`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void Mmc<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const auto idq = park(y + I, w[THETA]);
      const auto vdq = park(w + BUS, w[THETA]);

      f[ID] = -y[ID] + idq.d;
      f[IQ] = -y[IQ] + idq.q;
      f[VD] = -y[VD] + vdq.d;
      f[VQ] = -y[VQ] + vdq.q;

      const RealT cells    = static_cast<RealT>(num_cells_);
      const RealT omega    = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_;
      const T     vdc      = w[VPOS] - w[VNEG];
      const T     midpoint = HALF<RealT> * (w[VPOS] + w[VNEG]);

      // Circulating current that supplies the power of the legs, less that of the cells
      const T power = HALF<RealT> * varm_ * THREE<RealT> / TWO<RealT> * (w[MDQ] * idq.d + w[MDQ + 1] * idq.q);
      const T mean  = (power - (w[PPV] + w[PESS]) * this->va_system_base_) / (THREE<RealT> * varm_);

      T spread{ZERO<RealT>};
      f[IDC] = -y[IDC];
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const size_t upper   = 2 * phase;
        const size_t lower   = upper + 1;
        const T&     ic      = y[IC + phase];
        const T      i_upper = ic + HALF<RealT> * y[I + phase];
        const T      v_upper = armVoltage(upper, i_upper, y, yp, w, spread, f);
        const T      v_lower = armVoltage(lower, T(ic - HALF<RealT> * y[I + phase]), y, yp, w, spread, f);

        f[I + phase]   = -yp[I + phase] + (midpoint + HALF<RealT> * (v_lower - v_upper) - w[BUS + phase] - R_ * y[I + phase]) / L_;
        f[IC + phase]  = -yp[IC + phase] + (HALF<RealT> * (vdc - v_upper - v_lower) - data_.Ro * ic) / data_.Lo;
        f[IDC]        += i_upper;

        // The circulating current regulates the energy of the leg and of each arm, and balances the cells
        const T  angle      = w[THETA] + GAMMA[phase];
        const T  m          = w[MDQ] * std::cos(angle) - w[MDQ + 1] * std::sin(angle);
        const T  quadrature = w[MDQ] * std::sin(angle) + w[MDQ + 1] * std::cos(angle);
        const T& vu         = y[VAVG + upper];
        const T& vl         = y[VAVG + lower];
        const T  order      = mean + y[IBAL] * quadrature + data_.Ke * (data_.Vsm - HALF<RealT> * (vu + vl) + m * (vu - vl));
        const T  common     = HALF<RealT> * vdc - data_.Ro * order - omega * data_.Lo * y[IBAL] * m + data_.Kcirc * (ic - order);
        const T  leg        = HALF<RealT> * varm_ * m;

        // An arm inserts between none and all of its cells
        const T cell_u = Math::max(vu, V_MIN);
        const T cell_l = Math::max(vl, V_MIN);
        f[N + upper]   = (-v_upper + cell_u * Math::clamp((common - leg) / cell_u, ZERO<RealT>, cells)) / varm_;
        f[N + lower]   = (-v_lower + cell_l * Math::clamp((common + leg) / cell_l, ZERO<RealT>, cells)) / varm_;
      }

      // The balancing current follows the spread of the cell voltages, over one cycle
      const RealT v_min = SPREAD_MIN * data_.Vsm;
      const RealT limit = this->va_system_base_ / varm_;
      const T     sigma = std::sqrt(spread / (static_cast<RealT>(ARMS) * cells) + v_min * v_min) - v_min;

      f[IBAL] = -yp[IBAL] + this->freq_system_base_ * (limit * std::tanh(data_.Kbal * sigma / limit) - y[IBAL]);
    }

    /**
     * @brief Write the phase currents to the residual of the bus voltage, and
     *        the currents that the converter draws from the rails.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in MmcInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the buses from `BUS`, `VPOS` and `VNEG`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void Mmc<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = -y[IDC];
      f[VNEG] = y[IDC];
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[BUS + phase]  = y[I + phase];
        f[VNEG]        -= y[I + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit

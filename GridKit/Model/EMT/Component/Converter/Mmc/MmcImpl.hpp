/**
 * @file MmcImpl.hpp
 * @brief Modular multilevel converter initialization and residuals.
 */
#pragma once

#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/PwmImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

#include "Mmc.hpp"

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    Mmc<scalar_type, index_type>::Mmc(const ModelDataT& data)
      : data_(data), pwm_(data.pwm), count_(static_cast<RealT>(data.Npv + data.Ness + data.Nnormal)), pv_(data.grouped ? 1 : data.Npv), active_(pv_ + (data.grouped ? 1 : data.Ness)), cells_(active_ + (data.grouped ? 1 : data.Nnormal))
    {
      using Var           = InternalVariablesT;
      const IdxT phases   = data.Csm > 0 ? 3 : 0;
      const IdxT arms     = 2 * phases;
      const IdxT supplies = arms * active_;
      this->setLayout({3, 1, 2, 2, 6, phases, arms, static_cast<IdxT>(data.Csm > 0), arms * cells_, supplies, supplies, supplies, supplies}, {3, 1, 1}, {1, 2, 1, 1}, {});
      vlow_  = this->offset(Var::vlow);
      il_    = this->offset(Var::il);
      outer_ = this->offset(Var::outer);
      inner_ = this->offset(Var::inner);
      if (!data.initial_values.empty())
      {
        using Values = typename ModelDataT::InitialValues;
        i_           = requireInitialValue(data, Values::i, 3);
        for (auto input : Utilities::enum_values<InputsT>())
        {
          const auto key                    = Utilities::enum_cast<Values>(Utilities::enum_name(input)).value();
          inputs_[static_cast<IdxT>(input)] = requireInitialValue(data, key, input == InputsT::mdq ? 2 : 1);
        }
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Mmc<scalar_type, index_type>::verify() const
    {
      const auto&                d = data_;
      Model::ConfigurationChecks checks(CLASS_NAME);
      checks.check(d.Npv > 0 && d.Ness > 0 && d.Nnormal > 0, "Each arm requires PV, storage and normal cells");
      checks.check(d.Vsm > 0 && d.Ls > 0 && d.Lo > 0, "Vsm, Ls and Lo must be positive");
      checks.check(d.Rs >= 0 && d.Ro >= 0 && d.Csm >= 0, "Rs, Ro and Csm must be nonnegative");
      checks.check(d.Tmeas >= 0, "Tmeas must be nonnegative");
      if (d.Csm > 0)
      {
        checks.check(d.Kbal >= 0, "Kbal must be nonnegative");
        checks.check(d.Kcirc > 0 && d.Ke > 0 && d.Kb > 0, "Arm control gains must be positive");
        checks.check(d.Vpv > 0 && d.Vpv < d.Vsm && d.Vess > 0 && d.Vess < d.Vsm, "Input voltages must be positive and below Vsm");
        checks.check(d.Ldc > 0 && d.Cdc > 0 && d.Ress > 0, "Ldc, Cdc and Ress must be positive");
        checks.check(d.Kdc > 0 && d.Kpv > 0 && d.Ti > 0 && d.Tv > 0, "Cell gains and reset times must be positive");
        const auto pwm_checks = pwm_.verify();
        for (const auto& error : pwm_checks.errors())
        {
          checks.fail(error);
        }
      }
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::initialize()
    {
      const auto& d  = data_;
      auto*       y  = this->y_.getData();
      auto*       yp = this->yp_.getData();
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)))
      {
        return 1;
      }
      std::array<RealT, PESS + 1> w{};
      for (auto terminal : Utilities::enum_values<BusesT>())
      {
        const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(terminal));
        if (!bus || (terminal != BusesT::bus && bus->voltage().omega != 0))
        {
          return 1;
        }
        const auto& values = bus->voltage().values;
        for (IdxT k = 0; k < values.size(); ++k)
        {
          w[this->busOffset(terminal) + k] = values[k].real();
        }
      }
      for (auto input : Utilities::enum_values<InputsT>())
      {
        const auto& value = inputs_[static_cast<IdxT>(input)];
        if (value.omega != 0)
        {
          return 1;
        }
        for (IdxT k = 0; k < value.values.size(); ++k)
        {
          w[this->inputOffset(input) + k] = value.values[k].real();
        }
      }
      const RealT vdc = w[VPOS] - w[VNEG];
      if (vdc <= 0 || std::abs(i_.values[0] + i_.values[1] + i_.values[2]) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, std::abs(i_.values[0])))
      {
        return 1;
      }
      const RealT rated = d.Vsm * count_;
      const auto  i     = park(y + I, w[THETA]);
      const auto  v     = park(w.data() + BUS, w[THETA]);
      y[ID]             = i.d;
      y[IQ]             = i.q;
      y[VD]             = v.d;
      y[VQ]             = v.q;
      const RealT power = RealT{0.75} * rated * (w[MD] * i.d + w[MQ] * i.q) - (w[PPV] + w[PESS]) * this->va_system_base_;
      const RealT ic    = power / (THREE<RealT> * rated);
      if (d.Csm > 0)
      {
        std::fill_n(y + IC, 3, ic);
        std::fill(y + VAVG, y + IBAL, d.Vsm);
        y[IBAL] = 0;
        std::fill(y + VC, y + vlow_, d.Vsm);
        const RealT pess = w[PESS] * this->va_system_base_ / static_cast<RealT>(6 * d.Ness);
        const RealT disc = d.Vess * d.Vess - 4 * d.Ress * pess;
        if (disc < 0)
        {
          return 1;
        }
        for (IdxT j = 0; j < 6 * active_; ++j)
        {
          const bool pv = j % active_ < pv_;
          y[vlow_ + j]  = pv ? d.Vpv : HALF<RealT> * (d.Vess + std::sqrt(disc));
          y[il_ + j]    = (pv ? w[PPV] * this->va_system_base_ / static_cast<RealT>(6 * d.Npv) : pess) / y[vlow_ + j];
          y[outer_ + j] = y[il_ + j];
          y[inner_ + j] = 0;
        }
      }
      y[IDC] = ZERO<RealT>;
      for (IdxT k = 0; k < 3; ++k)
      {
        const RealT a      = w[THETA] - TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(k) / THREE<RealT>;
        const RealT m      = w[MD] * std::cos(a) - w[MQ] * std::sin(a);
        const RealT common = d.Csm > 0 ? (HALF<RealT> * vdc - d.Ro * ic) / rated : HALF<RealT>;
        for (IdxT side = 0; side < 2; ++side)
        {
          const RealT command = common + m * (side ? HALF<RealT> : -HALF<RealT>);
          y[N + 2 * k + side] = Math::clamp(command, ZERO<RealT>, ONE<RealT>);
        }
        y[IDC] += HALF<RealT> * (vdc + rated * (y[N + 2 * k + 1] - y[N + 2 * k])) * y[I + k];
      }
      y[IDC] = d.Csm > 0 ? THREE<RealT> * ic : (y[IDC] - (w[PPV] + w[PESS]) * this->va_system_base_) / vdc;

      // The arm and cell currents set the instantaneous slopes, including DC ripple.
      std::vector<RealT> f(this->size());
      internalResidual<RealT>(y, yp, w.data(), nullptr, f.data());
      for (IdxT k = 0; k < this->size(); ++k)
      {
        if (k < IDC || (k >= IC && k < VAVG) || k >= IBAL)
        {
          yp[k] += f[k];
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      const auto* y = this->y_.getData();
      for (IdxT k = 0; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = y[k];
        row.scale = std::abs(y[k]);
        if (k < 3)
        {
          row.value = i_.values[k];
          row.omega = i_.omega;
          row.scale = data_.Vsm * count_ / data_.Ls;
          state[this->residual_indices_[this->size() + BUS + k]].addCurrent(row.value, row.omega);
        }
      }
      state[this->residual_indices_[this->size() + VPOS]].addCurrent(-y[IDC], ZERO<RealT>);
      state[this->residual_indices_[this->size() + VNEG]].addCurrent(y[IDC], ZERO<RealT>);
      for (auto input : Utilities::enum_values<InputsT>())
      {
        if (this->initializeInput(state, input, inputs_[static_cast<IdxT>(input)]))
        {
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      for (auto input : Utilities::enum_values<InputsT>())
      {
        if (this->checkInput(state, input, inputs_[static_cast<IdxT>(input)]))
        {
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT k = 0; k < this->size(); ++k)
      {
        this->tag_[k] = (data_.Tmeas > 0 && (k == VD || k == VQ)) || k < IDC || (k >= IC && k < VAVG) || k >= IBAL;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Mmc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      using Var                            = InternalVariablesT;
      const RealT vtol                     = this->externalTolerance(BUS);
      const RealT vbase                    = vtol / rel_tol;
      const RealT itol                     = rel_tol * this->va_system_base_ / vbase;
      const RealT dc                       = rel_tol * this->va_system_base_ / (count_ * data_.Vsm);
      this->absoluteTolerance(Var::idc)[0] = dc;
      std::ranges::fill(this->absoluteTolerance(Var::ic), dc / THREE<RealT>);
      std::ranges::fill(this->absoluteTolerance(Var::ibal), dc);
      for (auto var : {Var::i, Var::idq})
      {
        std::ranges::fill(this->absoluteTolerance(var), itol);
      }
      std::ranges::fill(this->absoluteTolerance(Var::vdq), vtol);
      std::ranges::fill(this->absoluteTolerance(Var::n), rel_tol);
      for (auto var : {Var::vavg, Var::vc, Var::vlow, Var::inner})
      {
        std::ranges::fill(this->absoluteTolerance(var), rel_tol * data_.Vsm);
      }
      for (auto var : {Var::il, Var::outer})
      {
        std::ranges::fill(this->absoluteTolerance(var), dc / RealT{6});
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    T Mmc<scalar_type, index_type>::cellSupply(IdxT j, bool pv, const T& vc, const T* y, const T* yp, const T* w, T* f) const
    {
      const auto& d         = data_;
      const T&    v         = y[vlow_ + j];
      const T&    i         = y[il_ + j];
      const T     order     = pv ? w[PPV] * this->va_system_base_ / static_cast<RealT>(6 * d.Npv) : w[PESS] * this->va_system_base_ / static_cast<RealT>(6 * d.Ness);
      // PV current source at the specified operating point, or a Thevenin battery.
      const T     source    = pv ? order / d.Vpv : (d.Vess - v) / d.Ress;
      const T     error     = pv ? d.Kpv * (v - d.Vpv) : (order - v * i) / d.Vess;
      const T     iref      = y[outer_ + j] + error;
      const T     drop      = d.Kdc * (iref - i) + y[inner_ + j];
      const T     available = Math::max(vc, ONE<RealT>);
      const T     pole      = Math::clamp(v - drop, ZERO<RealT>, available);
      const T     m         = TWO<RealT> * pole / available - ONE<RealT>;
      T           s;
      pwm_.switching(&m, this->time(), &s);
      f[outer_ + j] = error / d.Tv - yp[outer_ + j];
      f[inner_ + j] = (v - pole - y[inner_ + j]) / d.Ti - yp[inner_ + j];
      f[vlow_ + j]  = (source - i) / d.Cdc - yp[vlow_ + j];
      f[il_ + j]    = (v - s * vc) / d.Ldc - yp[il_ + j];
      return s * i;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    T Mmc<scalar_type, index_type>::armVoltage(IdxT arm, const T& current, T& variance, const T* y, const T* yp, const T* w, T* f) const
    {
      const auto& d    = data_;
      const T&    mean = y[VAVG + arm];
      const T&    n    = y[N + arm];
      const T     bias = d.Kb * std::tanh(current * d.Vsm * count_ / this->va_system_base_ * 20.0) / d.Vsm;
      T           sum{ZERO<RealT>};
      T           voltage{ZERO<RealT>};
      for (IdxT k = 0; k < cells_; ++k)
      {
        const IdxT  j      = VC + arm * cells_ + k;
        const IdxT  group  = k < pv_ ? d.Npv : (k < active_ ? d.Ness : d.Nnormal);
        const RealT copies = d.grouped ? static_cast<RealT>(group) : ONE<RealT>;
        const T&    vc     = y[j];

        const T deviation  = mean - vc;
        variance          += copies * deviation * deviation;
        // Two monotone corrections retain both insertion limits at large imbalances.
        const T shift      = std::tanh(bias * deviation);
        const T first      = n + n * (ONE<RealT> - n) * shift;
        const T s          = first + first * (ONE<RealT> - first) * shift;
        T       supply{ZERO<RealT>};
        if (k < active_)
        {
          supply = cellSupply(arm * active_ + k, k < pv_, vc, y, yp, w, f);
        }
        f[j]     = (s * current + supply) / d.Csm - yp[j];
        sum     += copies * vc;
        voltage += copies * s * vc;
      }
      f[VAVG + arm] = sum / count_ - mean;
      return voltage;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    void Mmc<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const auto& d = data_;
      const auto  i = park(y + I, w[THETA]);
      const auto  v = park(w + BUS, w[THETA]);
      f[ID]         = i.d - y[ID];
      f[IQ]         = i.q - y[IQ];
      f[VD]         = v.d - y[VD] - d.Tmeas * yp[VD];
      f[VQ]         = v.q - y[VQ] - d.Tmeas * yp[VQ];

      const T     vdc   = w[VPOS] - w[VNEG];
      const T     mid   = HALF<RealT> * (w[VPOS] + w[VNEG]);
      const T     local = (w[PPV] + w[PESS]) * this->va_system_base_;
      const RealT rated = d.Vsm * count_;
      const T     power = RealT{0.75} * rated * (w[MD] * i.d + w[MQ] * i.q);
      T           dc{ZERO<RealT>};
      T           variance{ZERO<RealT>};
      for (IdxT k = 0; k < 3; ++k)
      {
        const T    angle = w[THETA] - TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(k) / THREE<RealT>;
        const T    m     = w[MD] * std::cos(angle) - w[MQ] * std::sin(angle);
        const IdxT u     = 2 * k;
        const IdxT l     = u + 1;
        T          vu, vl;
        if (d.Csm == ZERO<RealT>)
        {
          // All cell types have the same insertion fraction at fixed voltage.
          f[N + u]  = Math::clamp(HALF<RealT> * (ONE<RealT> - m), ZERO<RealT>, ONE<RealT>) - y[N + u];
          f[N + l]  = Math::clamp(HALF<RealT> * (ONE<RealT> + m), ZERO<RealT>, ONE<RealT>) - y[N + l];
          vu        = rated * y[N + u];
          vl        = rated * y[N + l];
          dc       += HALF<RealT> * (vdc + vl - vu) * y[I + k];
        }
        else
        {
          const T& ic  = y[IC + k];
          const T  iu  = ic + HALF<RealT> * y[I + k];
          const T  il  = ic - HALF<RealT> * y[I + k];
          vu           = armVoltage(u, iu, variance, y, yp, w, f);
          vl           = armVoltage(l, il, variance, y, yp, w, f);
          dc          += iu;
          f[IC + k]    = (HALF<RealT> * (vdc - vu - vl) - d.Ro * ic) / d.Lo - yp[IC + k];

          // Control total leg energy and transfer energy between its arms.
          const T& top        = y[VAVG + u];
          const T& bottom     = y[VAVG + l];
          // Quadrature current redistributes energy without commanding AC power.
          const T  quadrature = w[MD] * std::sin(angle) + w[MQ] * std::cos(angle);
          const T  balance    = y[IBAL] * quadrature;
          const T  drop       = TWO<RealT> * std::numbers::pi_v<RealT> * this->freq_system_base_ * d.Lo * y[IBAL] * m;
          const T  ref        = balance + (power - local) / (THREE<RealT> * rated) + d.Ke * (d.Vsm - HALF<RealT> * (top + bottom) + m * (top - bottom));
          const T  common     = HALF<RealT> * vdc - drop - d.Ro * ref + d.Kcirc * (ic - ref);
          const T  phase      = HALF<RealT> * rated * m;
          const T  upper      = count_ * Math::max(top, ONE<RealT>);
          const T  lower      = count_ * Math::max(bottom, ONE<RealT>);
          f[N + u]            = (upper * Math::clamp((common - phase) / upper, ZERO<RealT>, ONE<RealT>) - vu) / rated;
          f[N + l]            = (lower * Math::clamp((common + phase) / lower, ZERO<RealT>, ONE<RealT>) - vl) / rated;
        }
        const T e = mid + HALF<RealT> * (vl - vu);
        f[I + k]  = (e - w[BUS + k] - (d.Rs + HALF<RealT> * d.Ro) * y[I + k]) / (d.Ls + HALF<RealT> * d.Lo) - yp[I + k];
      }
      if (d.Csm > 0)
      {
        // Filter the within-arm RMS deviation over one cycle. Smooth at equal voltage.
        const RealT epsilon = RealT{1e-3} * d.Vsm;
        const T     spread  = std::sqrt(variance / (RealT{6} * count_) + epsilon * epsilon) - epsilon;
        const RealT limit   = this->va_system_base_ / rated;
        f[IBAL]             = this->freq_system_base_ * (limit * std::tanh(d.Kbal * spread / limit) - y[IBAL]) - yp[IBAL];
      }
      f[IDC] = d.Csm == ZERO<RealT> ? (dc - local - vdc * y[IDC]) / rated : dc - y[IDC];
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    void Mmc<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = -y[IDC];
      f[VNEG] = y[IDC];
      for (IdxT k = 0; k < 3; ++k)
      {
        f[BUS + k]  = y[I + k];
        f[VNEG]    -= y[I + k];
      }
    }

  } // namespace EMT
} // namespace GridKit

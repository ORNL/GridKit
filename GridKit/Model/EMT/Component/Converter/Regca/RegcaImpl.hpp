/**
 * @file RegcaImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT renewable energy generator/converter model.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Converter/Regca/Regca.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a converter and its rate-limit selections.
     *
     * @param[in] data Ratings, time constants and limits.
     */
    template <typename scalar_type, typename index_type>
    Regca<scalar_type, index_type>::Regca(const ModelDataT& data)
      : ComponentT(std::type_identity<Regca>{}),
        V_(data.V),
        mva_(data.mva),
        Tg_(data.Tg),
        TM_(data.TM),
        Rqmax_(data.Rqmax),
        Rqmin_(data.Rqmin),
        Rpmax_(data.Rpmax),
        IL1_(data.IL1),
        VL0_(data.VL0),
        VL1_(data.VL1),
        VA0_(data.VA0),
        VA1_(data.VA1),
        Vhvmax_(data.Vhvmax),
        Khv_(data.Khv),
        Qmin_(data.Qmin)
    {
      if (Rqmax_ > ZERO<RealT>)
      {
        rq_max_on_ = ONE<RealT>;
      }
      if (Rqmin_ < ZERO<RealT>)
      {
        rq_min_on_ = ONE<RealT>;
      }
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Regca<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::il, InternalVariablesT::il);
      this->setMonitor(MonitorableVariablesT::ip, InternalVariablesT::ip);
      this->setMonitor(MonitorableVariablesT::iq, InternalVariablesT::iq);
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
    }

    template <typename scalar_type, typename index_type>
    void Regca<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      vt_                 = requireInitialScalar(data, InitialValues::vt);
      theta_              = requireInitialScalar(data, InitialValues::theta);
      i_                  = requireInitialValue(data, InitialValues::i, PHASES);
    }

    /**
     * @brief Set the ceiling to its target, and the active and reactive
     *        currents from the balanced currents into the bus.
     *
     * @return 0 on success, 1 if the terminal voltage is negative or the
     *         currents are not balanced.
     */
    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::initialize()
    {
      InitialValue<RealT> balanced;
      balanced.omega = i_.omega;
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        balanced.values.push_back(i_.values[0] * std::polar(ONE<RealT>, GAMMA[phase]));
      }
      if (vt_ < ZERO<RealT> || !balanced.matches(i_))
      {
        Log::error() << this->id() << ": terminal voltage must be nonnegative and currents balanced\n";
        return 1;
      }

      const RealT rating = MEGA<RealT> * mva_ / this->va_system_base_;
      const RealT peak   = std::sqrt(TWO<RealT> / THREE<RealT>) * this->va_system_base_ / V_;
      const auto  dq     = i_.values[0] * std::polar(ONE<RealT>, -theta_) / peak;

      this->y(InternalVariablesT::il)[0] = rating * Math::linseg(vt_ / V_, VL0_, VL1_, IL1_);
      this->y(InternalVariablesT::ip)[0] = dq.real();
      this->y(InternalVariablesT::iq)[0] = -dq.imag();
      return i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i));
    }

    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus = this->connectedBus(BusesT::bus);
      const IdxT  i   = this->residualIndex(InternalVariablesT::i);

      state[this->residualIndex(InternalVariablesT::il)].scale = std::abs(this->y(InternalVariablesT::il)[0]) / TM_;
      state[this->residualIndex(InternalVariablesT::ip)].scale = std::abs(this->y(InternalVariablesT::ip)[0]) / Tg_;
      state[this->residualIndex(InternalVariablesT::iq)].scale = std::abs(this->y(InternalVariablesT::iq)[0]) / Tg_;
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        state[i + phase].scale = std::abs(i_.values[phase]);
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
      }
      return 0;
    }

    /**
     * @brief Check the ratings, the time constants, the voltage breakpoints,
     *        the ceiling target, the rate limits and the voltage response.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Regca<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Regca");
      checks.check(V_ > ZERO<RealT> && mva_ > ZERO<RealT>, "V and mva must be positive");
      checks.check(Tg_ > ZERO<RealT> && TM_ > ZERO<RealT>, "Tg and TM must be positive");
      checks.check(Rqmax_ >= ZERO<RealT> && Rqmin_ <= ZERO<RealT>, "Rqmin <= 0 <= Rqmax is required");
      checks.check(VL0_ >= ZERO<RealT> && VL1_ > VL0_, "VL0 must be nonnegative and below VL1");
      checks.check(VA0_ >= ZERO<RealT> && VA1_ > VA0_, "VA0 must be nonnegative and below VA1");
      checks.check(IL1_ > ZERO<RealT> && Rpmax_ > ZERO<RealT>, "IL1 and Rpmax must be positive");
      checks.check(Vhvmax_ > ZERO<RealT>, "Vhvmax must be positive");
      checks.check(Khv_ >= ZERO<RealT>, "Khv must be nonnegative");
      checks.check(Qmin_ <= ZERO<RealT>, "Qmin must be nonpositive");
      return checks;
    }

    /**
     * @brief Tag `il`, `ip` and `iq` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[IL] = true;
      this->tag_[IP] = true;
      this->tag_[IQ] = true;
      return 0;
    }

    /**
     * @brief Set the tolerances of the per-unit currents to `rel_tol`, and
     *        those of the currents into the bus to `rel_tol` times the system
     *        power base over the base voltage of the bus.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this converter.
     */
    template <typename scalar_type, typename index_type>
    int Regca<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();

      this->absoluteTolerance(InternalVariablesT::il)[0] = rel_tol;
      this->absoluteTolerance(InternalVariablesT::ip)[0] = rel_tol;
      this->absoluteTolerance(InternalVariablesT::iq)[0] = rel_tol;
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * this->va_system_base_ / v_base);
      return 0;
    }

    /**
     * @brief Write the residuals of the current ceiling, of the active and
     *        reactive currents and of the currents into the bus.
     *
     * The per-unit currents are on the system base, so the limits of the
     * data, in per unit of the rating, are multiplied by the rating in per
     * unit of the system base.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in RegcaInternalVariables order.
     * @param[in] w Bus voltage, phases a, b and c, then `vt`, `theta`, `ipcmd` and `iqcmd`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Regca<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      // Rating in per unit of the system base, and peak phase current of one per unit [A]
      const RealT rating = MEGA<RealT> * mva_ / this->va_system_base_;
      const RealT peak   = std::sqrt(TWO<RealT> / THREE<RealT>) * this->va_system_base_ / V_;

      const T vt = w[VT] / V_;

      const T target    = rating * Math::linseg(vt, VL0_, VL1_, IL1_);
      const T available = y[IL] * Math::linseg(vt, VA0_, VA1_, ONE<RealT>);
      const T ip_order  = w[IP_CMD] - std::fdim(w[IP_CMD], available);

      const T absorbed = rating * Khv_ * Math::ramp(vt - Vhvmax_);
      const T floor    = std::min(w[IQ_CMD], T{rating * Qmin_});
      const T iq_order = floor + std::fdim(w[IQ_CMD] - floor, absorbed);
      const T iq_rate  = (iq_order - y[IQ]) / Tg_;

      f[IL] = -yp[IL] + std::min((target - y[IL]) / TM_, T{rating * Rpmax_});
      f[IP] = -yp[IP] + (ip_order - y[IP]) / Tg_;
      f[IQ] = -yp[IQ] + iq_rate + rq_max_on_ * (std::min(iq_rate, T{rating * Rqmax_}) - iq_rate)
              + rq_min_on_ * (std::max(iq_rate, T{rating * Rqmin_}) - iq_rate);

#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const T angle = w[THETA] + GAMMA[phase];

        f[I + phase] = -y[I + phase] + peak * (y[IP] * std::cos(angle) + y[IQ] * std::sin(angle));
      }
    }

    /**
     * @brief Write `i` to the residual of the bus voltage.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in RegcaInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the bus from `BUS`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Regca<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[BUS + phase] = y[I + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit

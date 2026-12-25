/**
 * @file MmcAverageImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the average model of an EMT modular multilevel converter.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverage.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a converter, whose arms are in parallel for a phase current.
     *
     * @param[in] data Arm voltage and impedances.
     */
    template <typename scalar_type, typename index_type>
    MmcAverage<scalar_type, index_type>::MmcAverage(const ModelDataT& data)
      : ComponentT(std::type_identity<MmcAverage>{}),
        Varm_(data.Varm),
        R_(data.Rs + HALF<RealT> * data.Ro),
        L_(data.Ls + HALF<RealT> * data.Lo)
    {
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void MmcAverage<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
      this->setMonitor(MonitorableVariablesT::idc, InternalVariablesT::idc);
      this->setMonitor(MonitorableVariablesT::idq, InternalVariablesT::idq);
      this->setMonitor(MonitorableVariablesT::vdq, InternalVariablesT::vdq);
    }

    template <typename scalar_type, typename index_type>
    void MmcAverage<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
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
     * @brief Check the arm voltage and the impedance of a phase.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks MmcAverage<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("MmcAverage");
      checks.check(Varm_ > ZERO<RealT>, "Varm must be positive");
      checks.check(L_ > ZERO<RealT>, "Ls + Lo / 2 must be positive");
      checks.check(R_ >= ZERO<RealT>, "Rs + Ro / 2 must be nonnegative");
      return checks;
    }

    /**
     * @brief Set the currents, and the bus voltages on the d and q axes.
     *
     * @return 0 on success, 1 if the DC link has no voltage.
     */
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::initialize()
    {
      const auto& bus = this->connectedBus(BusesT::bus).initialVoltage();
      const RealT vdc = this->connectedBus(BusesT::vpos).initialVoltage().values[0].real() - this->connectedBus(BusesT::vneg).initialVoltage().values[0].real();
      if (vdc <= ZERO<RealT>)
      {
        Log::error() << this->id() << ": the DC link requires a positive voltage\n";
        return 1;
      }
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0)
      {
        return 1;
      }

      auto* y = this->y_.getData();

      std::array<RealT, PHASES> v;
      std::array<RealT, PHASES> e;
      legVoltages(theta_, mdq_.data(), e.data());
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        v[phase] = bus.values[phase].real();
      }

      const auto idq = park(y + I, theta_);
      const auto vdq = park(v.data(), theta_);
      y[IDC]         = (legPower(y + I, e.data(), vdc) - (ppv_ + pess_) * this->va_system_base_) / vdc;
      y[ID]          = idq.d;
      y[IQ]          = idq.q;
      y[VD]          = vdq.d;
      y[VQ]          = vdq.q;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto* y     = this->y_.getData();
      const auto& bus   = this->connectedBus(BusesT::bus);
      const RealT v     = std::abs(bus.initialVoltage().values[0]);
      const RealT i     = std::abs(i_.values[0]);
      const IdxT  first = this->residualIndex(InternalVariablesT::i);
      const IdxT  vneg  = this->connectedBus(BusesT::vneg).balance();
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        state[first + I + phase].scale = v;
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
        state[vneg].addCurrent(-i_.values[phase], i_.omega);
      }
      state[first + IDC].scale = i + std::abs(y[IDC]);
      state[first + ID].scale  = i;
      state[first + IQ].scale  = i;
      state[first + VD].scale  = v;
      state[first + VQ].scale  = v;
      state[this->connectedBus(BusesT::vpos).balance()].addCurrent(-y[IDC], ZERO<RealT>);
      state[vneg].addCurrent(y[IDC], ZERO<RealT>);
      return 0;
    }

    /**
     * @brief Tag `i` as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill_n(this->tag_.begin() + I, IDC - I, true);
      return 0;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage of the bus, or over the arm voltage
     *        for `idc`, and the voltage tolerances to `rel_tol` times the base
     *        voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this converter.
     */
    template <typename scalar_type, typename index_type>
    int MmcAverage<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      const RealT i_base = this->va_system_base_ / v_base;

      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * i_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::idc), rel_tol * this->va_system_base_ / Varm_);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::idq), rel_tol * i_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::vdq), rel_tol * v_base);
      return 0;
    }

    /**
     * @brief Voltage of each leg from the midpoint of the rails, half the
     *        difference of the arm voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] theta Angle of the d axis [rad].
     * @param[in] mdq Modulation signals, d then q.
     * @param[out] e Voltage of each leg [V].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void MmcAverage<scalar_type, index_type>::legVoltages(T theta, const T* mdq, T* e) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const T angle = theta + GAMMA[phase];
        e[phase]      = HALF<RealT> * Varm_ * (mdq[0] * std::cos(angle) - mdq[1] * std::sin(angle));
      }
    }

    /**
     * @brief Power that the legs draw from the DC link.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] i Phase currents into the bus [A].
     * @param[in] e Voltage of each leg from the midpoint of the rails [V].
     * @param[in] vdc Voltage of the DC link [V].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] T MmcAverage<scalar_type, index_type>::legPower(const T* i, const T* e, T vdc) const
    {
      T power{ZERO<RealT>};
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        power += (HALF<RealT> * vdc + e[phase]) * i[phase];
      }
      return power;
    }

    /**
     * @brief Write the residuals of the phase currents, of the rail current
     *        and of the currents and voltages on the d and q axes.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in MmcAverageInternalVariables order.
     * @param[in] w Bus voltages, phases a, b and c, the positive and the
     *              negative rail, then `theta`, `mdq`, `ppv` and `pess`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    MmcAverage<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      std::array<T, PHASES> e;
      legVoltages(w[THETA], w + MDQ, e.data());

      const T midpoint = HALF<RealT> * (w[VPOS] + w[VNEG]);
      const T vdc      = w[VPOS] - w[VNEG];
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[I + phase] = -L_ * yp[I + phase] - R_ * y[I + phase] + midpoint + e[phase] - w[BUS + phase];
      }

      const auto idq = park(y + I, w[THETA]);
      const auto vdq = park(w + BUS, w[THETA]);
      const T    p   = legPower(y + I, e.data(), vdc) - (w[PPV] + w[PESS]) * this->va_system_base_;

      f[IDC] = (-vdc * y[IDC] + p) / Varm_;
      f[ID]  = -y[ID] + idq.d;
      f[IQ]  = -y[IQ] + idq.q;
      f[VD]  = -y[VD] + vdq.d;
      f[VQ]  = -y[VQ] + vdq.q;
    }

    /**
     * @brief Write the phase currents to the residual of the bus voltage, and
     *        the currents that the converter draws from the rails.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in MmcAverageInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the buses from `BUS`, `VPOS` and `VNEG`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    MmcAverage<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = -y[IDC];
      f[VNEG] = y[IDC] - (y[I] + y[I + 1] + y[I + 2]);
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        f[BUS + phase] = y[I + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit

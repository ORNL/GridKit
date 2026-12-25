/**
 * @file TransformerImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT transformer.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a transformer and its per-unit bases.
     *
     * Layout: internal variables `i12`, `psi1` and `psi2` of size 3, and
     * buses `bus1` and `bus2` of size 3. `verify` reports invalid data.
     *
     * @param[in] data Ratings, per-unit parameters and connection maps.
     */
    template <typename scalar_type, typename index_type>
    Transformer<scalar_type, index_type>::Transformer(const ModelDataT& data)
      : ComponentT(std::type_identity<Transformer>{}),
        num_phases_(data.N),
        S_(data.S),
        V1_(data.V1),
        V2_(data.V2),
        f_b_(data.f),
        tap_(data.tap),
        R_(data.R),
        X_(data.X),
        I0_(data.I0),
        P0_(data.P0),
        knee_(data.knee),
        Lsat_(data.Lsat),
        split_(data.split)
    {
      const bool saturation = Lsat_ < ZERO<RealT> || Lsat_ > ZERO<RealT>;
      if (!saturation)
      {
        Lsat_ = TWO<RealT> * X_;
      }

      // An invalid map is replaced by the identity, which `verify` reports
      const bool first_valid  = connectionMap(data.P1, w1_.P);
      const bool second_valid = connectionMap(data.P2, w2_.P);
      connections_valid_      = first_valid && second_valid;

      omega_b_ = TWO<RealT> * std::numbers::pi_v<RealT> * f_b_;
      Rw_      = HALF<RealT> * R_;
      if (S_ > ZERO<RealT>)
      {
        Gc_ = P0_ / S_;
      }

      const auto setWinding = [this](Winding& winding, RealT voltage, RealT turns, RealT beta)
      {
        const RealT Vw = windingVoltage(winding.P, voltage);
        if (Vw > ZERO<RealT>)
        {
          winding.Vpk = std::numbers::sqrt2_v<RealT> * Vw;
          winding.Ipk = std::numbers::sqrt2_v<RealT> * S_ / (THREE<RealT> * Vw);
        }
        winding.turns = turns;
        winding.beta  = beta;
        winding.G     = beta * Gc_;
        winding.gain  = turns / (ONE<RealT> + turns * turns * Rw_ * winding.G);
      };
      setWinding(w1_, V1_, ONE<RealT>, split_);
      setWinding(w2_, V2_, tap_, ONE<RealT> - split_);

      const RealT Im2 = I0_ * I0_ - Gc_ * Gc_;
      if (Im2 > ZERO<RealT> && Lsat_ > ZERO<RealT>)
      {
        inv_Lm_ = std::sqrt(Im2);
        slope_  = ONE<RealT> / Lsat_ - inv_Lm_;
      }
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value, with the voltages on the winding bases and the currents of `im` and `iw` on the system base
    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::initializeMonitor()
    {
      const auto first = [this](IdxT phase)
      {
        const scalar_type* v = this->connectedBus(BusesT::bus1).y().getData();
        return windingValues(w1_, w1_.voltage(v, phase), this->y(InternalVariablesT::psi1)[phase], this->y(InternalVariablesT::i12)[phase]);
      };
      const auto second = [this](IdxT phase)
      {
        const scalar_type* v = this->connectedBus(BusesT::bus2).y().getData();
        return windingValues(w2_, w2_.voltage(v, phase), this->y(InternalVariablesT::psi2)[phase], -this->y(InternalVariablesT::i12)[phase]);
      };

      this->setMonitor(MonitorableVariablesT::i12, InternalVariablesT::i12);
      this->setMonitor(MonitorableVariablesT::psi1, InternalVariablesT::psi1);
      this->setMonitor(MonitorableVariablesT::psi2, InternalVariablesT::psi2);
      this->setMonitor(MonitorableVariablesT::e1, PHASES, [first](IdxT phase)
                       { return first(phase).e; });
      this->setMonitor(MonitorableVariablesT::e2, PHASES, [second](IdxT phase)
                       { return second(phase).e; });
      this->setMonitor(MonitorableVariablesT::im1, PHASES, [this, first](IdxT phase)
                       { return S_ / this->va_system_base_ * first(phase).im; });
      this->setMonitor(MonitorableVariablesT::im2, PHASES, [this, second](IdxT phase)
                       { return S_ / this->va_system_base_ * second(phase).im; });
      this->setMonitor(MonitorableVariablesT::iw1, PHASES, [this, first](IdxT phase)
                       { return S_ / this->va_system_base_ * first(phase).iw; });
      this->setMonitor(MonitorableVariablesT::iw2, PHASES, [this, second](IdxT phase)
                       { return S_ / this->va_system_base_ * second(phase).iw; });
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i12_ = requireInitialValue(data, ModelDataT::InitialValues::i12, num_phases_);
    }

    /**
     * @brief Initialize the flux linkages from the series current and the bus
     *        voltages, and check the voltage across the leakage reactance.
     *
     * The residual at the initial time has the real part of this voltage
     * only, so its phasor is checked here.
     */
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::initialize()
    {
      const auto& v1 = this->connectedBus(BusesT::bus1).initialVoltage();
      const auto& v2 = this->connectedBus(BusesT::bus2).initialVoltage();

      // Zeros have the frequency of any bus voltage
      const InitialValue<RealT> i12{v1.omega, i12_.values};
      if (v1.omega != v2.omega || !i12.matches(i12_))
      {
        Log::error() << this->id() << ": the frequencies of the series current and the bus voltages disagree\n";
        return 1;
      }
      initial1_ = initialWinding(w1_, v1, i12, ONE<RealT>);
      initial2_ = initialWinding(w2_, v2, i12, -ONE<RealT>);

      const std::complex<RealT> s{ZERO<RealT>, i12.omega / omega_b_};
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        // A saturated magnetizing current is not one phasor
        if ((w1_.beta > ZERO<RealT> && std::abs(initial1_.psi.values[phase]) >= knee_)
            || (w2_.beta > ZERO<RealT> && std::abs(initial2_.psi.values[phase]) >= knee_))
        {
          Log::error() << this->id() << ": the flux linkage reaches the knee on phase " << phase + 1 << '\n';
          return 1;
        }

        const auto  e1    = initial1_.e.values[phase];
        const auto  e2    = initial2_.e.values[phase];
        const RealT scale = std::max({ONE<RealT>, std::abs(e1), std::abs(e2)});
        if (!(std::abs(e1 - e2 - X_ * s * i12.values[phase]) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
        {
          Log::error() << this->id() << ": inconsistent series current on phase " << phase + 1 << '\n';
          return 1;
        }
      }

      if (i12.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12)) != 0
          || initial1_.psi.initialize(this->y(InternalVariablesT::psi1), this->yp(InternalVariablesT::psi1)) != 0
          || initial2_.psi.initialize(this->y(InternalVariablesT::psi2), this->yp(InternalVariablesT::psi2)) != 0)
      {
        return 1;
      }
      return 0;
    }

    /**
     * @brief Node voltage, flux linkage and current injection of `winding` below the knee.
     *
     * The flux linkage is the node voltage over `s`, and the magnetizing
     * current is the flux linkage over Lm, so the winding equations are linear
     * in the node voltage. The flux linkage at DC is zero.
     *
     * @param[in] winding Winding 1 or winding 2.
     * @param[in] v Bus voltage of the winding [V].
     * @param[in] i12 Series leakage current, at the frequency of `v`.
     * @param[in] sign Sign of `i12` into the node, 1 for winding 1 and -1 for winding 2.
     */
    template <typename scalar_type, typename index_type>
    auto Transformer<scalar_type, index_type>::initialWinding(const Winding& winding, const InitialValue<RealT>& v, const InitialValue<RealT>& i12, RealT sign) const
        -> InitialWinding
    {
      const std::complex<RealT> s{ZERO<RealT>, v.omega / omega_b_};
      const RealT               turns = winding.turns;

      // Admittance of the magnetizing branch
      std::complex<RealT> y = winding.G;
      if (v.omega > ZERO<RealT>)
      {
        y += winding.beta * inv_Lm_ / s;
      }

      InitialWinding initial;
      initial.e.omega   = v.omega;
      initial.psi.omega = v.omega;
      initial.i.omega   = v.omega;

      std::array<std::complex<RealT>, PHASES> iw;
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const auto          u      = winding.voltage(v.values.data(), phase);
        const auto          series = sign * i12.values[phase];
        const auto          e      = turns * (u - turns * Rw_ * series) / (ONE<RealT> + turns * turns * Rw_ * y);
        std::complex<RealT> psi{};
        if (v.omega > ZERO<RealT>)
        {
          psi = e / s;
        }
        iw[phase] = turns * (series + y * e);
        initial.e.values.push_back(e);
        initial.psi.values.push_back(psi);
      }
      initial.i.values.resize(PHASES);
      winding.inject(iw.data(), initial.i.values.data());
      return initial;
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const IdxT i12  = this->residualIndex(InternalVariablesT::i12);
      const IdxT psi1 = this->residualIndex(InternalVariablesT::psi1);
      const IdxT psi2 = this->residualIndex(InternalVariablesT::psi2);
      const IdxT bus1 = this->connectedBus(BusesT::bus1).balance();
      const IdxT bus2 = this->connectedBus(BusesT::bus2).balance();
      for (IdxT phase = 0; phase < PHASES; ++phase)
      {
        const RealT e1            = std::abs(initial1_.e.values[phase]);
        const RealT e2            = std::abs(initial2_.e.values[phase]);
        state[i12 + phase].scale  = e1 + e2;
        state[psi1 + phase].scale = e1;
        state[psi2 + phase].scale = e2;
        state[bus1 + phase].addCurrent(initial1_.i.values[phase], initial1_.i.omega);
        state[bus2 + phase].addCurrent(initial2_.i.values[phase], initial2_.i.omega);
      }
      return 0;
    }

    /**
     * @brief Check the ratings, the per-unit parameters and the connection maps.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Transformer<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Transformer");
      checks.check(num_phases_ == PHASES, "Number of phases must be 3");
      checks.check(S_ > ZERO<RealT> && V1_ > ZERO<RealT> && V2_ > ZERO<RealT> && f_b_ > ZERO<RealT>, "S, V1, V2 and f must be positive");
      checks.check(tap_ > ZERO<RealT>, "tap must be positive");
      checks.check(R_ >= ZERO<RealT>, "R must be nonnegative");
      checks.check(X_ > ZERO<RealT>, "X must be positive");
      checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
      checks.check(I0_ > Gc_, "I0 must exceed P0 / S");
      checks.check(knee_ > ZERO<RealT> && Lsat_ > ZERO<RealT>, "knee and Lsat must be positive");
      checks.check(split_ >= ZERO<RealT> && split_ <= ONE<RealT>, "split must be between 0 and 1");
      checks.check(connections_valid_,
                   "each column of P1 and P2 must have one 1, at most one -1 and zeros elsewhere");
      checks.check(slope_ > ZERO<RealT>, "the magnetizing inductance must exceed Lsat");
      return checks;
    }

    /**
     * @brief Tag every internal variable as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(this->tag_.begin(), this->tag_.end(), true);
      return 0;
    }

    /**
     * @brief Copy a connection map to row-major storage.
     *
     * @param[in] matrix Map of 3 rows and 3 columns, empty if omitted.
     * @param[out] map Row-major map, the identity if `matrix` is omitted or invalid.
     * @return True if `matrix` is omitted, or each of its columns has one 1,
     *         at most one -1 and zeros elsewhere.
     */
    template <typename scalar_type, typename index_type>
    bool Transformer<scalar_type, index_type>::connectionMap(const Matrix<RealT>& matrix, MapT& map)
    {
      map.fill(ZERO<RealT>);
      for (size_t column = 0; column < PHASES; ++column)
      {
        map[PHASES * column + column] = ONE<RealT>;
      }
      if (matrix.empty())
      {
        return true;
      }

      bool valid = matrix.size() == PHASES;
      for (const auto& row : matrix)
      {
        valid = valid && row.size() == PHASES;
      }
      if (!valid)
      {
        return false;
      }

      for (size_t column = 0; column < PHASES; ++column)
      {
        size_t plus  = 0;
        size_t minus = 0;
        for (size_t row = 0; row < PHASES; ++row)
        {
          const RealT entry = matrix[row][column];
          if (entry > ZERO<RealT>)
          {
            ++plus;
          }
          if (entry < ZERO<RealT>)
          {
            ++minus;
          }

          // An entry that is not zero has magnitude one
          const RealT magnitude = std::abs(entry);
          valid                 = valid && (magnitude <= ZERO<RealT> || (magnitude >= ONE<RealT> && magnitude <= ONE<RealT>) );
        }
        valid = valid && plus == 1 && minus <= 1;
      }
      if (!valid)
      {
        return false;
      }

      for (size_t row = 0; row < PHASES; ++row)
      {
        for (size_t column = 0; column < PHASES; ++column)
        {
          map[PHASES * row + column] = matrix[row][column];
        }
      }
      return true;
    }

    /**
     * @brief Rated RMS voltage across a winding.
     *
     * @param[in] map Row-major connection map of the terminal.
     * @param[in] V Rated line-to-line RMS voltage of the terminal.
     * @return The phase voltage scaled by the first column of `map` applied
     *         to the positive-sequence unit phasors.
     */
    template <typename scalar_type, typename index_type>
    typename Transformer<scalar_type, index_type>::RealT
    Transformer<scalar_type, index_type>::windingVoltage(const MapT& map, RealT V)
    {
      constexpr RealT SHIFT = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;

      const RealT real = map[0] + (map[PHASES] + map[2 * PHASES]) * std::cos(SHIFT);
      const RealT imag = (map[2 * PHASES] - map[PHASES]) * std::sin(SHIFT);
      return V / std::numbers::sqrt3_v<RealT> * std::hypot(real, imag);
    }

    /**
     * @brief Magnetizing current of flux linkage `psi`, a two-slope curve
     *        with its knees at plus and minus `knee_`.
     *
     * @tparam T Scalar type of the kernel.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] T Transformer<scalar_type, index_type>::magnetizing(T psi) const
    {
      return inv_Lm_ * psi + slope_ * (Math::ramp(psi - knee_) - Math::ramp(-psi - knee_));
    }

    /**
     * @brief Winding quantities of one phase of `winding`.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] winding Winding 1 or winding 2.
     * @param[in] u Per-unit voltage of the phase at the terminal.
     * @param[in] psi Magnetizing flux linkage of the node.
     * @param[in] series Series leakage current into the node.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] auto Transformer<scalar_type, index_type>::windingValues(const Winding& winding, T u, T psi, T series) const
        -> WindingValues<T>
    {
      const T m  = winding.beta * magnetizing(psi);
      const T iw = winding.gain * (series + m + winding.turns * winding.G * u);
      const T e  = winding.turns * (u - Rw_ * iw);
      return {e, m + winding.G * e, iw};
    }

    /**
     * @brief Write the series leakage and the magnetizing equations of each phase.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, in `TransformerInternalVariables` order.
     * @param[in] w Bus voltages, those of `bus1` and then `bus2`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Transformer<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const auto first  = windingValues(w1_, w1_.voltage(w + BUS1, phase), y[PSI1 + phase], y[I12 + phase]);
        const auto second = windingValues(w2_, w2_.voltage(w + BUS2, phase), y[PSI2 + phase], -y[I12 + phase]);

        f[I12 + phase]  = X_ / omega_b_ * yp[I12 + phase] + second.e - first.e;
        f[PSI1 + phase] = yp[PSI1 + phase] / omega_b_ - first.e;
        f[PSI2 + phase] = yp[PSI2 + phase] / omega_b_ - second.e;
      }
    }

    /**
     * @brief Write the winding currents to the residuals of the bus voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in `TransformerInternalVariables` order.
     * @param[in] w Bus voltages, those of `bus1` and then `bus2`.
     * @param[in] yp,wp Unused.
     * @param[out] f External residuals, those of `bus1` and then `bus2`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Transformer<scalar_type, index_type>::externalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      std::array<T, PHASES> iw1;
      std::array<T, PHASES> iw2;
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        iw1[phase] = windingValues(w1_, w1_.voltage(w + BUS1, phase), y[PSI1 + phase], y[I12 + phase]).iw;
        iw2[phase] = windingValues(w2_, w2_.voltage(w + BUS2, phase), y[PSI2 + phase], -y[I12 + phase]).iw;
      }
      w1_.inject(iw1.data(), f + BUS1);
      w2_.inject(iw2.data(), f + BUS2);
    }
  } // namespace EMT
} // namespace GridKit

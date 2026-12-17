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
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a transformer and its per-unit bases.
     *
     * Layout: internal variables `i12`, `psi1` and `psi2` of size 3,
     * buses `bus1` and `bus2` of size 3, and six outputs of size 3.
     * `verify` reports invalid data.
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
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i1_                 = requireInitialValue(data, InitialValues::i1, PHASES);
      i2_                 = requireInitialValue(data, InitialValues::i2, PHASES);
      e1_                 = requireInitialValue(data, InitialValues::e1, PHASES);
      e2_                 = requireInitialValue(data, InitialValues::e2, PHASES);
      im1_                = requireInitialValue(data, InitialValues::im1, PHASES);
      im2_                = requireInitialValue(data, InitialValues::im2, PHASES);
      iw1_                = requireInitialValue(data, InitialValues::iw1, PHASES);
      iw2_                = requireInitialValue(data, InitialValues::iw2, PHASES);
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::initialize()
    {
      const auto* bus1 = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus1));
      const auto* bus2 = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus2));
      if (!bus1 || !bus2 || e1_.values.size() != PHASES || e2_.values.size() != PHASES)
      {
        return 1;
      }
      const RealT               rating = S_ / this->va_system_base_;
      const RealT               omega  = e1_.omega;
      const std::complex<RealT> s{0, omega / omega_b_};
      InitialValue<RealT>       psi1, psi2, i12;
      psi1.omega = psi2.omega = i12.omega = omega;
      for (IdxT k = 0; k < PHASES; ++k)
      {
        const auto a = e1_.values[k];
        const auto b = e2_.values[k];
        psi1.values.push_back(omega == 0 ? 0 : a / s);
        psi2.values.push_back(omega == 0 ? 0 : b / s);
        // Use the winding currents to avoid subtracting nearly equal voltages at no load.
        const auto series = (iw1_.values[k] - im1_.values[k]) / rating;
        if (std::abs(a - b - X_ * s * series) > INITIAL_STATE_TOLERANCE<RealT> * std::max({ONE<RealT>, std::abs(a), std::abs(b)}))
        {
          return 1;
        }
        i12.values.push_back(series);
      }
      const auto winding = [&](const Winding& w, const InitialValue<RealT>& v, const InitialValue<RealT>& psi, const InitialValue<RealT>& e, const InitialValue<RealT>& im, const InitialValue<RealT>& iw, RealT sign, InitialValue<RealT>& injection)
      {
        InitialValue<RealT> voltage, magnetizing_current, current;
        voltage.omega = magnetizing_current.omega = current.omega = injection.omega = omega;
        std::array<std::complex<RealT>, PHASES> winding_current;
        for (IdxT k = 0; k < PHASES; ++k)
        {
          // A saturated magnetizing current cannot be represented by a single phasor.
          if (w.beta > ZERO<RealT> && std::abs(psi.values[k]) >= knee_)
          {
            return false;
          }
          const auto u       = w.voltage(v.values.data(), k);
          const auto series  = sign * i12.values[k];
          const auto re      = windingValues(w, u.real(), psi.values[k].real(), series.real());
          const auto im_part = windingValues(w, u.imag(), psi.values[k].imag(), series.imag());
          voltage.values.emplace_back(re.e, im_part.e);
          magnetizing_current.values.emplace_back(rating * re.im, rating * im_part.im);
          winding_current[k] = {re.iw, im_part.iw};
          current.values.push_back(rating * winding_current[k]);
        }
        injection.values.resize(PHASES);
        w.inject(winding_current.data(), injection.values.data());
        return v.omega == omega && voltage.matches(e) && magnetizing_current.matches(im) && current.matches(iw);
      };
      if (!winding(w1_, bus1->voltage(), psi1, e1_, im1_, iw1_, ONE<RealT>, current1_) || !winding(w2_, bus2->voltage(), psi2, e2_, im2_, iw2_, -ONE<RealT>, current2_) || !current1_.matches(i1_) || !current2_.matches(i2_))
      {
        return 1;
      }
      return psi1.initialize(this->y(InternalVariablesT::psi1), this->yp(InternalVariablesT::psi1)) || psi2.initialize(this->y(InternalVariablesT::psi2), this->yp(InternalVariablesT::psi2)) || i12.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12));
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.omega = e1_.omega;
        row.value = {this->y_.getData()[k], row.omega == ZERO<RealT> ? ZERO<RealT> : -this->yp_.getData()[k] / row.omega};
        row.scale = std::abs(row.value);
      }
      for (IdxT k = 0; k < PHASES; ++k)
      {
        state[this->residual_indices_[this->size() + BUS1 + k]].addCurrent(current1_.values[k], current1_.omega);
        state[this->residual_indices_[this->size() + BUS2 + k]].addCurrent(current2_.values[k], current2_.omega);
      }
      this->initializeOutput(state, OutputsT::e1, e1_);
      this->initializeOutput(state, OutputsT::e2, e2_);
      this->initializeOutput(state, OutputsT::im1, im1_);
      this->initializeOutput(state, OutputsT::im2, im2_);
      this->initializeOutput(state, OutputsT::iw1, iw1_);
      this->initializeOutput(state, OutputsT::iw2, iw2_);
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

    /**
     * @brief Write winding quantity `output` of each phase.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    Transformer<scalar_type, index_type>::output(OutputsT output, const T* y, const T*, const T* w, const T*, T* f) const
    {
      // The voltages are on the winding bases, and the currents on the system base
      RealT scale = S_ / this->va_system_base_;
      if (output == OutputsT::e1 || output == OutputsT::e2)
      {
        scale = ONE<RealT>;
      }

#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < PHASES; ++phase)
      {
        const auto first  = windingValues(w1_, w1_.voltage(w + BUS1, phase), y[PSI1 + phase], y[I12 + phase]);
        const auto second = windingValues(w2_, w2_.voltage(w + BUS2, phase), y[PSI2 + phase], -y[I12 + phase]);

        // In TransformerOutputs order
        const std::array<T, Utilities::enum_size<TransformerOutputs>()> values{first.e, second.e, first.im, second.im, first.iw, second.iw};

        f[phase] = scale * values[static_cast<size_t>(output)];
      }
    }
  } // namespace EMT
} // namespace GridKit

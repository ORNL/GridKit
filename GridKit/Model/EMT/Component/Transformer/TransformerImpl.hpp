/**
 * @file TransformerImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT transformer.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Transformer/Transformer.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a three-phase bank of two-winding transformers
     *
     * System sizes:
     * - Number of equations = 15
     * - Number of independent variables = 15
     */
    template <typename scalar_type, typename index_type>
    Transformer<scalar_type, index_type>::Transformer(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[TransformerBuses::bus1] = {.voltage = V1A, .current = I1A};
      this->buses_[TransformerBuses::bus2] = {.voltage = V2A, .current = I2A};

      initializeParameters(data);
      setDerivedParameters();
      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    Transformer<scalar_type, index_type>::~Transformer() = default;

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "Transformer");

      S_     = reader.readReal(ParameterT::S).value_or(S_);
      V1_    = reader.readReal(ParameterT::V1).value_or(V1_);
      V2_    = reader.readReal(ParameterT::V2).value_or(V2_);
      f_b_   = reader.readReal(ParameterT::f).value_or(f_b_);
      P1_    = reader.template read<Matrix<RealT>>(ParameterT::P1).value_or(P1_);
      P2_    = reader.template read<Matrix<RealT>>(ParameterT::P2).value_or(P2_);
      tap_   = reader.readReal(ParameterT::tap).value_or(tap_);
      R_     = reader.readReal(ParameterT::R).value_or(R_);
      X_     = reader.readReal(ParameterT::X).value_or(X_);
      I0_    = reader.readReal(ParameterT::I0).value_or(I0_);
      P0_    = reader.readReal(ParameterT::P0).value_or(P0_);
      knee_  = reader.readReal(ParameterT::knee).value_or(knee_);
      Lsat_  = reader.readReal(ParameterT::Lsat).value_or(TWO<RealT> * X_);
      split_ = reader.readReal(ParameterT::split).value_or(split_);

      if (!data.initial_values.empty())
      {
        i12_ = requireInitialValue(data, InitialValueT::i12, 3);
      }
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::setDerivedParameters()
    {
      omega_b_ = TWO<RealT> * std::numbers::pi_v<RealT> * f_b_;
      Rw_      = HALF<RealT> * R_;
      // Leave invalid ratings for verify() to report before any equations run.
      if (S_ <= ZERO<RealT> || V1_ <= ZERO<RealT> || V2_ <= ZERO<RealT> || P0_ < ZERO<RealT>)
      {
        return;
      }
      Gc_ = P0_ / S_;
      if (I0_ > Gc_ && Lsat_ > ZERO<RealT>)
      {
        Lm_    = ONE<RealT> / std::sqrt((I0_ - Gc_) * (I0_ + Gc_));
        slope_ = ONE<RealT> / Lsat_ - ONE<RealT> / Lm_;
      }

      // A winding to ground has the phase voltage, and one between two phases the line-to-line voltage
      const auto connects_phases = [](const auto& row)
      {
        return !row.empty() && row.front() < ZERO<RealT>;
      };
      Vpk1_ = std::sqrt(TWO<RealT> / THREE<RealT>) * V1_;
      Vpk2_ = std::sqrt(TWO<RealT> / THREE<RealT>) * V2_;
      if (std::ranges::any_of(P1_, connects_phases))
      {
        Vpk1_ *= std::numbers::sqrt3_v<RealT>;
      }
      if (std::ranges::any_of(P2_, connects_phases))
      {
        Vpk2_ *= std::numbers::sqrt3_v<RealT>;
      }
      Ipk1_ = TWO<RealT> * S_ / (THREE<RealT> * Vpk1_);
      Ipk2_ = TWO<RealT> * S_ / (THREE<RealT> * Vpk2_);
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Transformer<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Transformer");
      bus_ports_.verify(checks, {3, 3});
      checks.check(S_ > ZERO<RealT>, "S must be positive");
      checks.check(V1_ > ZERO<RealT>, "V1 must be positive");
      checks.check(V2_ > ZERO<RealT>, "V2 must be positive");
      checks.check(f_b_ > ZERO<RealT>, "f must be positive");
      checks.check(tap_ > ZERO<RealT>, "tap must be positive");
      checks.check(R_ >= ZERO<RealT>, "R must be nonnegative");
      checks.check(X_ > ZERO<RealT>, "X must be positive");
      checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
      checks.check(I0_ > Gc_, "I0 must exceed P0 / S");
      checks.check(knee_ > ZERO<RealT>, "knee must be positive");
      checks.check(Lsat_ > ZERO<RealT> && Lsat_ < Lm_, "Lsat must be positive and less than the magnetizing inductance");
      checks.check(split_ >= ZERO<RealT> && split_ <= ONE<RealT>, "split must be between 0 and 1");
      for (const auto* map : {&P1_, &P2_})
      {
        bool valid = map->size() == 3 && std::ranges::all_of(*map, [](const auto& row)
                                                             { return row.size() == 3; });

        std::array<std::ptrdiff_t, 3> negative{};
        for (size_t column = 0; valid && column < 3; ++column)
        {
          const std::array<RealT, 3> entries{(*map)[0][column], (*map)[1][column], (*map)[2][column]};

          const auto positive = std::ranges::count(entries, ONE<RealT>);
          const auto zeros    = std::ranges::count(entries, ZERO<RealT>);
          negative[column]    = std::ranges::count(entries, -ONE<RealT>);

          valid = positive == 1 && negative[column] <= 1 && positive + negative[column] + zeros == 3 && negative[column] == negative[0];
        }
        checks.check(valid, "the 3 columns of P1 and P2 must each have one 1 and otherwise zeros, or each have one 1, one -1 and one zero");
      }
      return checks;
    }

    /**
     * @brief Initialize the flux linkages and the winding currents from the
     *        series current and the bus voltages.
     *
     * Below the knee, the magnetizing branch of a winding is an admittance.
     */
    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::initialize()
    {
      if (this->initializeVariables(I12A, 3, i12_) != 0)
      {
        return -1;
      }

      const auto v1 = bus_ports_[TransformerBuses::bus1].initialVoltage();
      const auto v2 = bus_ports_[TransformerBuses::bus2].initialVoltage();
      if (v1.values.size() != 3 || v2.values.size() != 3)
      {
        Log::error() << "Transformer: missing initial winding voltages\n";
        return -1;
      }
      if (!v1.sameFrequency(v2.omega)
          || (!v1.sameFrequency(i12_.omega)
              && std::ranges::any_of(i12_.values, [](const auto& i)
                                     { return magnitude(i) > INITIAL_STATE_TOLERANCE<RealT>; })))
      {
        Log::error() << "Transformer: expected winding voltages and series current at the same frequency\n";
        return -1;
      }

      InitialValue<RealT> drop{v1.omega, std::vector<Pair<RealT>>(3)};

      // a is the winding ratio, sign orients the series current into the node,
      // and beta is the winding's share of the magnetizing branch.
      const auto initializeWinding = [this, &drop](const InitialValue<RealT>& v, const Matrix<RealT>& P, RealT Vpk, RealT a, RealT sign, RealT beta, IdxT psi_offset, IdxT iw_offset)
      {
        const RealT omega = v.omega / omega_b_;
        const RealT r     = a * a * Rw_;
        const RealT G     = beta * Gc_;

        // The flux linkage and its current are zero at DC
        RealT x_inv{0.0};
        if (omega > ZERO<RealT>)
        {
          x_inv = ONE<RealT> / omega;
        }
        const RealT B = -beta / Lm_ * x_inv;

        InitialValue<RealT> psi{v.omega, std::vector<Pair<RealT>>(3)};
        InitialValue<RealT> iw{v.omega, std::vector<Pair<RealT>>(3)};
        for (size_t phase = 0; phase < 3; ++phase)
        {
          Pair<RealT> s;
          Pair<RealT> u;
          for (size_t part = 0; part < 2; ++part)
          {
            s[part] = sign * i12_.values[phase][part];
            u[part] = a / Vpk * (P[0][phase] * v.values[0][part] + P[1][phase] * v.values[1][part] + P[2][phase] * v.values[2][part]) - r * s[part];
          }

          // The node voltage e = u / (1 + r (G + j B))
          const RealT re    = ONE<RealT> + r * G;
          const RealT im    = r * B;
          const RealT scale = re * re + im * im;

          const Pair<RealT> e{(re * u[0] + im * u[1]) / scale, (re * u[1] - im * u[0]) / scale};

          if (omega == ZERO<RealT> && magnitude(e) > INITIAL_STATE_TOLERANCE<RealT>)
          {
            Log::error() << "Transformer: a steady DC flux requires zero node voltage\n";
            return -1;
          }
          drop.values[phase][0] += sign * e[0];
          drop.values[phase][1] += sign * e[1];
          psi.values[phase]      = {e[1] * x_inv, -e[0] * x_inv};
          iw.values[phase]       = {a * (s[0] + G * e[0] - B * e[1]), a * (s[1] + G * e[1] + B * e[0])};

          if (a * beta * slope_ * Math::ramp(magnitude(psi.values[phase]) - knee_) > INITIAL_STATE_TOLERANCE<RealT>)
          {
            Log::error() << "Transformer: the magnetizing flux linkage must be below the knee\n";
            return -1;
          }
        }
        if (this->initializeVariables(psi_offset, 3, psi) != 0 || this->initializeVariables(iw_offset, 3, iw) != 0)
        {
          return -1;
        }
        return 0;
      };

      if (initializeWinding(v1, P1_, Vpk1_, ONE<RealT>, ONE<RealT>, split_, PSI1A, IW1A) != 0
          || initializeWinding(v2, P2_, Vpk2_, tap_, -ONE<RealT>, ONE<RealT> - split_, PSI2A, IW2A) != 0)
      {
        return -1;
      }

      // The full voltage phasor across the leakage reactance must agree with i12.
      auto        expected = i12_;
      const RealT x        = X_ * (i12_.omega / omega_b_);
      for (auto& value : expected.values)
      {
        value = {-x * value[1], x * value[0]};
      }
      if (!drop.matches(expected))
      {
        Log::error() << "Transformer: inconsistent series current and winding voltages\n";
        return -1;
      }
      return 0;
    }

    /**
     * @brief Internal residual
     *
     * The leakage reactance between the nodes, and the flux linkage and the
     * winding current of each node. The magnetizing current has a second
     * slope from the knee.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] inline int Transformer<scalar_type, index_type>::evaluateInternalResidual(
        const T* y, const T* yp, const T* w, T* f) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < 3; ++phase)
      {
        const T i12  = y[I12A + phase];
        const T psi1 = y[PSI1A + phase];
        const T psi2 = y[PSI2A + phase];
        const T iw1  = y[IW1A + phase];
        const T iw2  = y[IW2A + phase];

        const T v1 = (P1_[0][phase] * w[V1A] + P1_[1][phase] * w[V1A + 1] + P1_[2][phase] * w[V1A + 2]) / Vpk1_;
        const T v2 = (P2_[0][phase] * w[V2A] + P2_[1][phase] * w[V2A + 1] + P2_[2][phase] * w[V2A + 2]) / Vpk2_;
        const T e1 = v1 - Rw_ * iw1;
        const T e2 = tap_ * (v2 - Rw_ * iw2);
        const T m1 = psi1 / Lm_ + slope_ * (Math::ramp(psi1 - knee_) - Math::ramp(-psi1 - knee_));
        const T m2 = psi2 / Lm_ + slope_ * (Math::ramp(psi2 - knee_) - Math::ramp(-psi2 - knee_));

        f[I12A + phase]  = -X_ / omega_b_ * yp[I12A + phase] + e1 - e2;
        f[PSI1A + phase] = -yp[PSI1A + phase] / omega_b_ + e1;
        f[PSI2A + phase] = -yp[PSI2A + phase] / omega_b_ + e2;
        f[IW1A + phase]  = -iw1 + i12 + split_ * (m1 + Gc_ * e1);
        f[IW2A + phase]  = -iw2 + tap_ * (-i12 + (ONE<RealT> - split_) * (m2 + Gc_ * e2));
      }
      return 0;
    }

    /// Coupling residual, the winding currents seen from each bus
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] inline int Transformer<scalar_type, index_type>::evaluateCouplingResidual(
        const T* y, [[maybe_unused]] const T* yp, [[maybe_unused]] const T* w, T* h) const
    {
#pragma clang loop unroll(full)
      for (size_t phase = 0; phase < 3; ++phase)
      {
        h[I1A + phase] = -Ipk1_ * (P1_[phase][0] * y[IW1A] + P1_[phase][1] * y[IW1A + 1] + P1_[phase][2] * y[IW1A + 2]);
        h[I2A + phase] = -Ipk2_ * (P2_[phase][0] * y[IW2A] + P2_[phase][1] * y[IW2A + 1] + P2_[phase][2] * y[IW2A + 2]);
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Transformer<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::i12, 3, [this](IdxT phase)
                    { return y_.getData()[I12A + phase]; });
      monitor_->set(Variable::psi1, 3, [this](IdxT phase)
                    { return y_.getData()[PSI1A + phase]; });
      monitor_->set(Variable::psi2, 3, [this](IdxT phase)
                    { return y_.getData()[PSI2A + phase]; });
      monitor_->set(Variable::e1, 3, [this](IdxT phase)
                    {
                      const auto& bus = bus_ports_[TransformerBuses::bus1];
                      return (P1_[0][phase] * bus.voltage(0) + P1_[1][phase] * bus.voltage(1) + P1_[2][phase] * bus.voltage(2)) / Vpk1_ - Rw_ * y_.getData()[IW1A + phase]; });
      monitor_->set(Variable::e2, 3, [this](IdxT phase)
                    {
                      const auto& bus = bus_ports_[TransformerBuses::bus2];
                      return tap_ * ((P2_[0][phase] * bus.voltage(0) + P2_[1][phase] * bus.voltage(1) + P2_[2][phase] * bus.voltage(2)) / Vpk2_ - Rw_ * y_.getData()[IW2A + phase]); });
      monitor_->set(Variable::im1, 3, [this](IdxT phase)
                    { return S_ / this->va_system_base_ * (y_.getData()[IW1A + phase] - y_.getData()[I12A + phase]); });
      monitor_->set(Variable::im2, 3, [this](IdxT phase)
                    { return S_ / this->va_system_base_ * (y_.getData()[IW2A + phase] / tap_ + y_.getData()[I12A + phase]); });
      monitor_->set(Variable::iw1, 3, [this](IdxT phase)
                    { return S_ / this->va_system_base_ * y_.getData()[IW1A + phase]; });
      monitor_->set(Variable::iw2, 3, [this](IdxT phase)
                    { return S_ / this->va_system_base_ * y_.getData()[IW2A + phase]; });
    }
  } // namespace EMT
} // namespace GridKit

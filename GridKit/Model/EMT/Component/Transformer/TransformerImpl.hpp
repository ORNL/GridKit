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
    template <typename scalar_type, typename index_type>
    Transformer<scalar_type, index_type>::Transformer(const ModelDataT& data)
    {
      using Parameter = typename ModelDataT::Parameters;
      const Model::ParameterReader reader(data, "Transformer");
      num_cores_ = reader.readInteger(Parameter::num_cores).value_or(num_cores_);
      S_         = reader.readReal(Parameter::S).value_or(S_);
      V_[0]      = reader.readReal(Parameter::V1).value_or(V_[0]);
      V_[1]      = reader.readReal(Parameter::V2).value_or(V_[1]);
      V_[2]      = reader.readReal(Parameter::V3).value_or(V_[2]);
      f_b_       = reader.readReal(Parameter::f).value_or(f_b_);
      tap_       = reader.readReal(Parameter::tap).value_or(tap_);
      R12_       = reader.readReal(Parameter::R).value_or(R12_);
      R13_       = reader.readReal(Parameter::R13).value_or(R13_);
      R23_       = reader.readReal(Parameter::R23).value_or(R23_);
      X12_       = reader.readReal(Parameter::X).value_or(X12_);
      X13_       = reader.readReal(Parameter::X13).value_or(X13_);
      X23_       = reader.readReal(Parameter::X23).value_or(X23_);
      I0_        = reader.readReal(Parameter::I0).value_or(I0_);
      P0_        = reader.readReal(Parameter::P0).value_or(P0_);
      knee_      = reader.readReal(Parameter::knee).value_or(knee_);
      Lsat_      = reader.readReal(Parameter::Lsat).value_or(TWO<RealT> * X12_);
      split_     = reader.readReal(Parameter::split).value_or(split_);
      if (V_[2] > ZERO<RealT>)
      {
        num_windings_ = 3;
      }
      else if (data.parameters.contains(Parameter::P3) || R13_ != 0 || R23_ != 0 || X13_ != 0 || X23_ != 0 || data.initial_values.contains(ModelDataT::InitialValues::i13))
      {
        connections_valid_ = false;
      }
      setCore();
      size_ = numVariables() * num_cores_;
      ends_.resize(num_cores_);
      for (auto& ends : ends_)
      {
        ends.fill(INVALID_INDEX<IdxT>);
      }
      const std::array maps{Parameter::P1, Parameter::P2, Parameter::P3};
      for (IdxT k = 0; k < num_windings_; ++k)
      {
        const auto map = reader.template read<Matrix<RealT>>(maps[k]).value_or(Matrix<RealT>{});
        widths_[k]     = map.empty() ? num_cores_ : map.size();
        std::vector<Ends> ends(num_cores_);
        if (!connectionMap(map, ends) || ends.empty())
        {
          connections_valid_ = false;
          continue;
        }
        const RealT Vw = windingVoltage(ends, V_[k]);
        if (Vw > ZERO<RealT>)
        {
          core_.windings[k].Vpk = std::numbers::sqrt2_v<RealT> * Vw;
          core_.windings[k].Ipk = TWO<RealT> * S_ / (static_cast<RealT>(num_cores_) * core_.windings[k].Vpk);
        }
        for (IdxT c = 0; c < num_cores_; ++c)
        {
          if (ends[c].plus != INVALID_INDEX<IdxT>)
          {
            ends_[c][2 * k] = w_size_ + ends[c].plus;
          }
          if (ends[c].minus != INVALID_INDEX<IdxT>)
          {
            ends_[c][2 * k + 1] = w_size_ + ends[c].minus;
          }
        }
        this->buses_[static_cast<Bus>(k)]  = {.voltage = w_size_, .current = w_size_};
        w_size_                           += widths_[k];
      }
      this->buses_[Bus::bus3].active = num_windings_ == 3;
      h_size_                        = w_size_;
      if (!data.initial_values.empty())
      {
        i12_ = requireInitialValue(data, ModelDataT::InitialValues::i12, num_cores_);
        if (num_windings_ == 3)
        {
          i13_ = requireInitialValue(data, ModelDataT::InitialValues::i13, num_cores_);
        }
      }
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    Transformer<scalar_type, index_type>::~Transformer() = default;

    /**
     * @brief Set the parameters of one core from the short-circuit and the no-load test.
     *
     * The impedances that involve an absent winding 3 are zero, which leaves
     * half of the short-circuit resistance to each of the other two windings.
     */
    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::setCore()
    {
      core_.omega_b = TWO<RealT> * std::numbers::pi_v<RealT> * f_b_;
      core_.L12     = X12_ / core_.omega_b;
      core_.L13     = X13_ / core_.omega_b;
      core_.L1      = HALF<RealT> * (X12_ + X13_ - X23_) / core_.omega_b;

      auto& [first, second, third] = core_.windings;
      first.R                      = HALF<RealT> * (R12_ + R13_ - R23_);
      second.R                     = HALF<RealT> * (R12_ + R23_ - R13_);
      third.R                      = HALF<RealT> * (R13_ + R23_ - R12_);

      const RealT Gc    = P0_ / S_;
      const RealT share = (ONE<RealT> - split_) / static_cast<RealT>(num_windings_ - 1);
      first.beta        = split_;
      for (IdxT winding = 1; winding < num_windings_; ++winding)
      {
        core_.windings[winding].turns = tap_;
        core_.windings[winding].beta  = share;
      }
      for (auto& winding : core_.windings)
      {
        winding.G = winding.beta * Gc;
      }

      core_.curve.knee = knee_;
      const RealT Im2  = I0_ * I0_ - Gc * Gc;
      if (Im2 > ZERO<RealT> && Lsat_ > ZERO<RealT>)
      {
        core_.inv_Lm     = std::sqrt(Im2);
        core_.curve.gain = ONE<RealT> / (Lsat_ * core_.inv_Lm) - ONE<RealT>;
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Transformer<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Transformer");
      for (IdxT k = 0; k < WINDINGS; ++k)
      {
        const auto& port = bus_ports_[static_cast<Bus>(k)];
        checks.check(k < num_windings_ ? port.connected() && port.size() == widths_[k] : !port.connected(), std::format("invalid bus at winding {}", k + 1));
      }
      checks.check(num_cores_ > 0, "Number of cores must be positive");
      checks.check(S_ > ZERO<RealT> && V_[0] > ZERO<RealT> && V_[1] > ZERO<RealT> && f_b_ > ZERO<RealT>, "S, V1, V2 and f must be positive");
      checks.check(V_[2] >= ZERO<RealT>, "V3 must be nonnegative");
      checks.check(tap_ > ZERO<RealT>, "tap must be positive");
      for (IdxT winding = 0; winding < num_windings_; ++winding)
      {
        checks.check(core_.windings[winding].R >= ZERO<RealT>, std::format("the resistance of winding {} must be nonnegative", winding + 1));
        checks.check(core_.windings[winding].Ipk > ZERO<RealT>, std::format("winding {} has no rated voltage at the phases of its map", winding + 1));
      }
      checks.check(X12_ > ZERO<RealT>, "X must be positive");
      checks.check(num_windings_ < WINDINGS || core_.L12 * core_.L13 > core_.L1 * core_.L1, "X, X13 and X23 must give a positive definite leakage matrix");
      checks.check(P0_ >= ZERO<RealT>, "P0 must be nonnegative");
      checks.check(I0_ > P0_ / S_, "I0 must exceed P0 / S");
      checks.check(knee_ > ZERO<RealT> && Lsat_ > ZERO<RealT>, "knee and Lsat must be positive");
      checks.check(split_ >= ZERO<RealT> && split_ <= ONE<RealT>, "split must be between 0 and 1");
      checks.check(connections_valid_,
                   "P1, P2 and P3 must have one column per core, each with one 1 or one -1 or both, and zeros elsewhere");
      checks.check(core_.curve.gain > ZERO<RealT>, "the magnetizing inductance must exceed Lsat");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    bool Transformer<scalar_type, index_type>::connectionMap(const Matrix<RealT>& matrix, std::vector<Ends>& ends)
    {
      if (matrix.empty())
      {
        for (IdxT core = 0; core < ends.size(); ++core)
        {
          ends[core].plus = core;
        }
        return true;
      }

      for (IdxT phase = 0; phase < matrix.size(); ++phase)
      {
        if (matrix[phase].size() != ends.size())
        {
          return false;
        }
        for (IdxT core = 0; core < ends.size(); ++core)
        {
          const RealT entry = matrix[phase][core];
          IdxT*       end   = &ends[core].plus;
          if (entry == ZERO<RealT>)
          {
            continue;
          }
          if (entry < ZERO<RealT>)
          {
            end = &ends[core].minus;
          }
          if (std::abs(entry) != ONE<RealT> || *end != INVALID_INDEX<IdxT>)
          {
            return false;
          }
          *end = phase;
        }
      }
      // A three-core bank has a single voltage rating on each side.
      if (ends.size() == 3)
      {
        const auto between = [](Ends e)
        { return e.plus < 3 && e.minus < 3; };
        for (const auto& e : ends)
        {
          if (between(e) != between(ends.front()) || (e.plus >= 3 && e.minus >= 3))
          {
            return false;
          }
        }
      }
      return std::ranges::none_of(ends, [](const Ends& winding)
                                  { return winding.plus == INVALID_INDEX<IdxT> && winding.minus == INVALID_INDEX<IdxT>; });
    }

    /**
     * @brief Rated RMS voltage across a winding.
     *
     * The rated voltage of a three-core bank is line to line. Its first three
     * terminal phases have positive sequence, and any other, such as a
     * neutral, has no voltage.
     *
     * @param[in] ends Ends of the winding of each core.
     * @param[in] V Rated RMS voltage of the terminal.
     */
    template <typename scalar_type, typename index_type>
    typename Transformer<scalar_type, index_type>::RealT
    Transformer<scalar_type, index_type>::windingVoltage(const std::vector<Ends>& ends, RealT V)
    {
      constexpr IdxT  PHASES{3};
      constexpr RealT SHIFT = TWO<RealT> * std::numbers::pi_v<RealT> / THREE<RealT>;
      if (ends.size() != PHASES)
      {
        return V;
      }

      const auto phasor = [](IdxT phase)
      {
        std::complex<RealT> value{};
        if (phase < PHASES)
        {
          value = std::polar(ONE<RealT>, -SHIFT * static_cast<RealT>(phase));
        }
        return value;
      };
      return V / std::numbers::sqrt3_v<RealT> * std::abs(phasor(ends[0].plus) - phasor(ends[0].minus));
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::appendSaturations(std::vector<Saturation<RealT, IdxT>>& terms) const
    {
      for (IdxT c = 0; c < num_cores_; ++c)
      {
        for (IdxT k = 0; k < num_windings_; ++k)
        {
          const auto& at    = core_.windings[k];
          const auto  scale = at.turns * at.beta * core_.inv_Lm;
          if (scale != ZERO<RealT> && core_.curve.gain != ZERO<RealT>)
          {
            terms.push_back({this->f_indices_.getData()[index(CoreT::CURRENT[k], c)],
                             this->y_indices_.getData()[index(CoreT::FLUX[k], c)],
                             scale,
                             core_.curve});
          }
        }
      }
    }

    template <typename scalar_type, typename index_type>
    auto Transformer<scalar_type, index_type>::initialNode(IdxT winding, Complex u, Complex series, RealT omega) const
        -> InitialNode
    {
      const auto&               at = core_.windings[winding];
      const std::complex<RealT> s{ZERO<RealT>, omega / core_.omega_b};
      u /= at.Vpk;

      // Admittance of the magnetizing branch
      std::complex<RealT> y = at.G;
      if (omega > ZERO<RealT>)
      {
        y += at.beta * core_.inv_Lm / s;
      }

      InitialNode node{};
      node.e = at.turns * (u - at.turns * at.R * series) / (ONE<RealT> + at.turns * at.turns * at.R * y);
      if (omega > ZERO<RealT>)
      {
        node.psi = node.e / s;
      }
      node.iw = at.turns * (series + y * node.e);
      return node;
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::initialize()
    {
      if (this->initializeVariables(0, num_cores_, i12_) != 0 || (num_windings_ == 3 && this->initializeVariables(index(CoreT::I13, 0), num_cores_, i13_) != 0))
      {
        return -1;
      }
      const RealT omega  = bus_ports_[Bus::bus1].initialVoltage().omega;
      const auto  agrees = [omega](const InitialValue<RealT>& v)
      {
        return v.omega == omega || InitialValue<RealT>{omega, v.values}.matches(v);
      };
      if (!agrees(i12_) || !agrees(i13_))
      {
        return -1;
      }
      std::vector<Complex> voltages;
      for (IdxT k = 0; k < num_windings_; ++k)
      {
        const auto v = bus_ports_[static_cast<Bus>(k)].initialVoltage();
        if (!agrees(v))
        {
          return -1;
        }
        for (const auto& [re, im] : v.values)
        {
          voltages.emplace_back(re, im);
        }
      }

      for (IdxT c = 0; c < num_cores_; ++c)
      {
        const Complex second{i12_.values[c][0], i12_.values[c][1]};
        const Complex third    = num_windings_ == 3 ? Complex{i13_.values[c][0], i13_.values[c][1]} : Complex{};
        const Complex series[] = {second + third, -second, -third};
        const auto    v        = [&](IdxT end)
        { return end == INVALID_INDEX<IdxT> ? Complex{} : voltages[end]; };
        std::array<InitialNode, 3> nodes{};
        RealT                      scale = ONE<RealT>;
        for (IdxT k = 0; k < num_windings_; ++k)
        {
          const auto u     = v(ends_[c][2 * k]) - v(ends_[c][2 * k + 1]);
          nodes[k]         = initialNode(k, u, series[k], omega);
          const auto& node = nodes[k];
          if (omega == ZERO<RealT> && std::abs(node.e) > INITIAL_STATE_TOLERANCE<RealT>)
          {
            Log::error() << "Transformer: nonzero DC voltage drives the flux on core " << c + 1 << '\n';
            return -1;
          }
          if (core_.windings[k].beta > ZERO<RealT> && std::abs(node.psi) >= knee_)
          {
            Log::error() << "Transformer: the flux linkage reaches the knee on core " << c + 1 << '\n';
            return -1;
          }
          scale          = std::max(scale, std::abs(node.e));
          const auto set = [&](IdxT variable, Complex value)
          {
            const auto i     = index(variable, c);
            y_.getData()[i]  = value.real();
            yp_.getData()[i] = -omega * value.imag();
          };
          set(CoreT::FLUX[k], node.psi);
          set(CoreT::CURRENT[k], node.iw);
        }
        const Complex s{ZERO<RealT>, omega};
        const auto    drop12 = nodes[0].e - nodes[1].e - s * (core_.L12 * second + core_.L1 * third);
        const auto    drop13 = num_windings_ == 3 ? nodes[0].e - nodes[2].e - s * (core_.L1 * second + core_.L13 * third) : Complex{};
        if (!(std::abs(drop12) + std::abs(drop13) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
        {
          Log::error() << "Transformer: inconsistent series current on core " << c + 1 << '\n';
          return -1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    void Transformer<scalar_type, index_type>::gatherCore(IdxT core, const ScalarT* y, const ScalarT* yp, const ScalarT* w, RealT* x) const
    {
      for (IdxT k = 0; k < numVariables(); ++k)
      {
        x[k]                   = y[index(k, core)];
        x[CoreT::INTERNAL + k] = yp[index(k, core)];
      }
      for (IdxT k = 0; k < CoreT::ENDS; ++k)
      {
        const auto end = ends_[core][k];
        if (end != INVALID_INDEX<IdxT>)
        {
          x[2 * CoreT::INTERNAL + k] = w[end];
        }
      }
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y, const ScalarT* yp, const ScalarT* w, ScalarT* f) const
    {
      for (IdxT c = 0; c < num_cores_; ++c)
      {
        std::array<RealT, CoreT::INPUTS>   x{};
        std::array<RealT, CoreT::INTERNAL> residual;
        gatherCore(c, y, yp, w, x.data());
        core_.evaluateInternalResidual(x.data(), x.data() + CoreT::INTERNAL, x.data() + 2 * CoreT::INTERNAL, residual.data());
        for (IdxT k = 0; k < numVariables(); ++k)
        {
          f[index(k, c)] = residual[k];
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int Transformer<scalar_type, index_type>::evaluateCouplingResidual(const ScalarT* y, const ScalarT*, const ScalarT*, ScalarT* h) const
    {
      std::fill_n(h, h_size_, ZERO<RealT>);
      for (IdxT c = 0; c < num_cores_; ++c)
      {
        std::array<RealT, CoreT::INTERNAL> local{};
        std::array<RealT, CoreT::ENDS>     currents;
        for (IdxT k = 0; k < num_windings_; ++k)
        {
          const auto at = CoreT::CURRENT[k];
          local[at]     = y[index(at, c)];
        }
        core_.template evaluateCouplingResidual<RealT>(local.data(), nullptr, nullptr, currents.data());
        for (IdxT k = 0; k < CoreT::ENDS; ++k)
        {
          const auto end = ends_[c][k];
          if (end != INVALID_INDEX<IdxT>)
          {
            h[end] += currents[k];
          }
        }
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
      constexpr std::array flux{Variable::psi1, Variable::psi2, Variable::psi3};
      constexpr std::array current{Variable::iw1, Variable::iw2, Variable::iw3};
      constexpr std::array voltage{Variable::e1, Variable::e2, Variable::e3};
      constexpr std::array exciting{Variable::im1, Variable::im2, Variable::im3};

      monitor_->set(Variable::i12, num_cores_, [this](IdxT c)
                    { return y_.getData()[index(CoreT::I12, c)]; });
      if (num_windings_ == 3)
      {
        monitor_->set(Variable::i13, num_cores_, [this](IdxT c)
                      { return y_.getData()[index(CoreT::I13, c)]; });
      }
      IdxT offset = 0;
      for (IdxT k = 0; k < num_windings_; ++k)
      {
        monitor_->set(flux[k], num_cores_, [this, k](IdxT c)
                      { return y_.getData()[index(CoreT::FLUX[k], c)]; });
        monitor_->set(current[k], num_cores_, [this, k](IdxT c)
                      { return S_ / this->va_system_base_ * y_.getData()[index(CoreT::CURRENT[k], c)]; });
        monitor_->set(voltage[k], num_cores_, [this, k, offset](IdxT c)
                      {
          const auto& at=core_.windings[k];
          const auto& port=bus_ports_[static_cast<Bus>(k)];
          const auto v=[&](IdxT end){return end==INVALID_INDEX<IdxT> ? ZERO<RealT> : port.voltage(end-offset);};
          const auto u=(v(ends_[c][2*k])-v(ends_[c][2*k+1]))/at.Vpk;
          return at.turns*(u-at.R*y_.getData()[index(CoreT::CURRENT[k],c)]); });
        monitor_->set(exciting[k], num_cores_, [this, k](IdxT c)
                      {
          const auto* y=y_.getData();
          const RealT i12=y[index(CoreT::I12,c)];
          const RealT i13=num_windings_==3 ? y[index(CoreT::I13,c)] : ZERO<RealT>;
          const RealT series[]={i12+i13,-i12,-i13};
          return S_/this->va_system_base_*(y[index(CoreT::CURRENT[k],c)]/core_.windings[k].turns-series[k]); });
        offset += widths_[k];
      }
    }
  } // namespace EMT
} // namespace GridKit

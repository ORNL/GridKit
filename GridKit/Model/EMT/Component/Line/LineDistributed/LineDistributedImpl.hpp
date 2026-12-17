/**
 * @file LineDistributedImpl.hpp
 * @brief Terminal equations and initialization of an EMT distributed line.
 */

#pragma once

#include <algorithm>
#include <numeric>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Line/LineDistributed/LineDistributed.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Each terminal drives the local admittance and sends its reflected current to the opposite terminal.
    template <typename scalar_type, typename index_type>
    LineDistributed<scalar_type, index_type>::LineDistributed(const ModelDataT& data)
      : num_phases_(data.N), num_conductors_(data.K), proper_(stableProper(data.Yc)), dimensions_(data.K == data.H.K)
    {
      for (const IdxT phase : data.conductors)
      {
        c_.push_back(phase - 1);
      }
      terminal1_.yc       = &this->template addSubmodel<VectorFitT>(Submodel::yc1, data.Yc);
      terminal2_.yc       = &this->template addSubmodel<VectorFitT>(Submodel::yc2, data.Yc);
      terminal1_.incoming = &this->template addSubmodel<PropagationT>(Submodel::h21, data.H);
      terminal2_.incoming = &this->template addSubmodel<PropagationT>(Submodel::h12, data.H);

      const IdxT K  = data.K;
      const IdxT ny = terminal1_.yc->size();
      this->setLayout({K, K}, {data.N, data.N}, {ny, ny, K, K}, {K, K, K, K});

      const auto read = [&](InputsT input, ComponentT& source)
      {
        std::vector<IdxT> indices(source.size());
        std::iota(indices.begin(), indices.end(), IdxT{0});
        if (this->connectInput(input, source, indices))
        {
          dimensions_ = false;
        }
        return this->inputOffset(input);
      };

      const auto wire = [&](Terminal& end, Terminal& other, InputsT yc, InputsT h)
      {
        end.bus_offset   = this->busOffset(end.bus);
        end.i_ref_offset = this->offset(end.ref);
        end.yc_offset    = read(yc, *end.yc);
        end.i_inc_offset = read(h, end.incoming->outputSignal());
        std::vector<IdxT> v, i_ref(K);
        for (const IdxT phase : c_)
        {
          v.push_back(this->local(end.bus, phase));
        }
        std::iota(i_ref.begin(), i_ref.end(), end.i_ref_offset);
        if (end.yc->connectInput(VectorFitInputs::u, *this, v) || other.incoming->connectInput(PropagationInputs::u, *this, i_ref))
        {
          dimensions_ = false;
        }
      };
      wire(terminal1_, terminal2_, InputsT::yc1, InputsT::h21);
      wire(terminal2_, terminal1_, InputsT::yc2, InputsT::h12);

      if (!data.initial_values.empty())
      {
        using InitialValues = typename ModelDataT::InitialValues;
        terminal1_.i_ref    = requireInitialValue(data, InitialValues::i_ref1, K);
        terminal2_.i_ref    = requireInitialValue(data, InitialValues::i_ref2, K);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineDistributed<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LineDistributed");
      checks.check(num_phases_ > 0 && num_conductors_ > 0, "N and K must be positive");
      checks.check(c_.size() == num_conductors_, "Specify one phase per conductor");
      std::vector<bool> covered(num_phases_);
      for (const IdxT phase : c_)
      {
        if (phase < num_phases_)
        {
          covered[phase] = true;
        }
        else
        {
          checks.fail("Phase out of range");
        }
      }
      checks.check(std::ranges::all_of(covered, [](bool v)
                                       { return v; }),
                   "Every phase must have a conductor");
      checks.check(dimensions_ && terminal1_.yc->numInputs() == num_conductors_ && terminal1_.yc->numOutputs() == num_conductors_, "Yc and H must be K by K");
      checks.check(proper_, "Yc must be stable and proper");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::initialize()
    {
      const auto init = [&](Terminal& end, const Terminal& other) -> int
      {
        const auto* bus = modelCast<Bus<ScalarT, IdxT>>(&this->connectedBus(end.bus));
        if (!bus || end.i_ref.initialize(this->y(end.ref), this->yp(end.ref)) != 0)
        {
          return 1;
        }
        InitialValue<RealT> v;
        v.omega = bus->voltage().omega;
        for (const IdxT phase : c_)
        {
          v.values.push_back(bus->voltage().values[phase]);
        }
        if (end.yc->initialize(v, end.i_c) != 0 || end.incoming->initialize(other.i_ref, end.i_inc) != 0)
        {
          return 1;
        }
        for (IdxT k = 0; k < num_conductors_; ++k)
        {
          const auto  i_ref = end.i_ref.values[k];
          const auto  i_c   = TWO<RealT> * end.i_c.values[k];
          const auto  i_inc = end.i_inc.values[k];
          const RealT scale = std::max({ONE<RealT>, std::abs(i_ref), std::abs(i_c), std::abs(i_inc)});
          const auto  dc    = (end.i_c.omega == 0 ? i_c : 0) - (end.i_inc.omega == 0 ? i_inc : 0) - (end.i_ref.omega == 0 ? i_ref : 0);
          const auto  ac    = (end.i_c.omega != 0 ? i_c : 0) - (end.i_inc.omega != 0 ? i_inc : 0) - (end.i_ref.omega != 0 ? i_ref : 0);
          if (!(std::max(std::abs(dc), std::abs(ac)) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
          {
            Log::error() << this->id() << ": inconsistent reflected current on conductor " << k + 1 << '\n';
            return 1;
          }
        }
        return 0;
      };
      return init(terminal1_, terminal2_) || init(terminal2_, terminal1_);
    }

    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (const auto* end : {&terminal1_, &terminal2_})
      {
        for (IdxT k = 0; k < num_conductors_; ++k)
        {
          auto& reflected = state[this->variable_indices_[end->i_ref_offset + k]];
          reflected.value = end->i_ref.values[k];
          reflected.omega = end->i_ref.omega;
          reflected.scale = std::abs(reflected.value) + TWO<RealT> * std::abs(end->i_c.values[k]) + std::abs(end->i_inc.values[k]);
          auto& incident  = state[this->variable_indices_[this->size() + end->i_inc_offset + k]];
          incident.value  = end->i_inc.values[k];
          incident.omega  = end->i_inc.omega;
          incident.scale  = std::abs(incident.value);
          auto& bus       = state[this->residual_indices_[this->local(end->bus, c_[k])]];
          bus.addCurrent(end->i_inc.values[k], end->i_inc.omega);
          bus.addCurrent(-end->i_c.values[k], end->i_c.omega);
        }
        this->initializeOutput(state, end->characteristic, end->i_c);
        this->initializeOutput(state, end->incident, end->i_inc);
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LineDistributed<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      for (const auto* end : {&terminal1_, &terminal2_})
      {
        for (IdxT k = 0; k < num_conductors_; ++k)
        {
          const RealT v_base                            = this->externalTolerance(end->bus_offset + c_[k]) / rel_tol;
          const RealT tol                               = rel_tol * this->va_system_base_ / v_base;
          this->absoluteTolerance(end->ref)[k]          = tol;
          this->outputTolerance(end->characteristic)[k] = tol;
          this->outputTolerance(end->incident)[k]       = tol;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    T LineDistributed<scalar_type, index_type>::characteristic(const Terminal& end, IdxT k, const T* w) const
    {
      return end.yc->template outputEntry<T>(k, w + end.yc_offset, w + end.bus_offset, nullptr, c_);
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineDistributed<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      for (const auto* end : {&terminal1_, &terminal2_})
      {
        for (IdxT k = 0; k < num_conductors_; ++k)
        {
          f[end->i_ref_offset + k] = -y[end->i_ref_offset + k] + TWO<RealT> * characteristic(*end, k, w) - w[end->i_inc_offset + k];
        }
      }
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineDistributed<scalar_type, index_type>::externalResidual(const T*, const T*, const T* w, const T*, T* f) const
    {
      for (const auto* end : {&terminal1_, &terminal2_})
      {
        for (IdxT k = 0; k < num_conductors_; ++k)
        {
          f[end->bus_offset + c_[k]] += w[end->i_inc_offset + k] - characteristic(*end, k, w);
        }
      }
    }

    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineDistributed<scalar_type, index_type>::output(OutputsT port, const T*, const T*, const T* w, const T*, T* f) const
    {
      const auto& end = (port == terminal1_.characteristic || port == terminal1_.incident) ? terminal1_ : terminal2_;
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        f[k] = port == end.characteristic ? characteristic(end, k, w) : w[end.i_inc_offset + k];
      }
    }
  } // namespace EMT
} // namespace GridKit

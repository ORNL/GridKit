/**
 * @file PropagationImpl.hpp
 * @brief Delayed parallel matrix responses.
 */

#pragma once

#include <format>
#include <numeric>
#include <optional>

#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Delay/Delay.hpp>
#include <GridKit/Model/EMT/Operators/Shift/Propagation/Propagation.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// The fit owns its pole states. Only the fitted output enters the delay history.
    template <typename scalar_type, typename index_type>
    class Propagation<scalar_type, index_type>::Mode final : public Component<scalar_type, index_type>
    {
      using VectorFitT = VectorFit<scalar_type, index_type>;
      using DelayT     = Delay<RealT, IdxT>;
      enum class Inputs : size_t
      {
        u,
        memory
      };
      enum class Submodels : size_t
      {
        h
      };

    public:
      using BusesT = Utilities::EmptyEnum;
      enum class OutputsT : size_t
      {
        y
      };

      Mode(const PropagationModeData<RealT, IdxT>& data, Propagation& parent)
        : fit_(this->template addSubmodel<VectorFitT>(Submodels::h, data.H)),
          sum_(parent.outputSignal()),
          delay_(data.tau),
          proper_(stableProper(data.H)),
          positive_(std::isfinite(data.tau) && data.tau > ZERO<RealT>)
      {
        const auto K = parent.num_channels_;
        this->setLayout({}, {}, {K, fit_.size()}, {K});
        std::vector<IdxT> u(K), memory(fit_.size());
        std::iota(u.begin(), u.end(), IdxT{0});
        std::iota(memory.begin(), memory.end(), IdxT{0});
        this->connectInput(Inputs::u, parent, u);
        this->connectInput(Inputs::memory, fit_, std::move(memory));
        fit_.connectInput(VectorFitInputs::u, *this, u);
        this->connectOutput(OutputsT::y, sum_, std::move(u));
        if (known_.resize(K) != 0)
        {
          throw std::bad_alloc{};
        }
      }

      Model::ConfigurationChecks verify() const override
      {
        Model::ConfigurationChecks checks("Propagation");
        checks.check(positive_, "tau must be finite and positive");
        checks.check(proper_, "H must be stable and proper");
        checks.check(fit_.numInputs() == known_.getSize() && fit_.numOutputs() == known_.getSize(), "H must be K by K");
        return checks;
      }

      using ComponentT::initialize;

      int initialize(const InitialValue<RealT>& u, InitialValue<RealT>& y)
      {
        InitialValue<RealT> w;
        if (fit_.initialize(u, w) != 0)
        {
          return 1;
        }
        const auto z = delay_.initialize(w);
        for (IdxT k = 0; k < z.values.size(); ++k)
        {
          y.values[k] += z.values[k];
        }
        cached_.reset();
        return 0;
      }

      bool hasHistory() const override
      {
        return true;
      }

      RealT nextArrival() const override
      {
        return delay_.nextArrival();
      }

      bool applyArrival(RealT t) override
      {
        cached_.reset();
        return delay_.applyArrival(t);
      }

      void acceptStep(RealT t, bool restart) override
      {
        const auto [w, wp] = this->gather();
        const auto memory  = this->inputOffset(Inputs::memory);
        delay_.accept(t, restart, [&](IdxT k)
                      { return typename DelayT::Sample{fit_.outputEntry(k, w + memory, w), fit_.outputEntry(k, wp + memory, wp)}; });
        cached_.reset();
      }

      int allocate() override
      {
        weight_ = ONE<RealT>;
        cached_.reset();
        return ComponentT::allocate(*this);
      }

      template <typename T>
      void internalResidual(const T*, const T*, const T*, const T*, T*) const
      {
      }

      // Track the full matrix once. At a trial time only its scalar interpolation weight changes.
      template <typename T>
      void output(OutputsT, const T*, const T*, const T* w, const T*, T* f) const
      {
        const auto memory = this->inputOffset(Inputs::memory);
        for (IdxT k = 0; k < known_.getSize(); ++k)
        {
          f[k] = weight_ * fit_.outputEntry(k, w + memory, w);
        }
      }

      int evaluateResidual() override
      {
        interpolate();
        auto f = sum_.getResidual(SignalInternalVariables::s);
        for (IdxT k = 0; k < f.size(); ++k)
        {
          f[k] += known_.getData()[k];
        }
        return weight_ == ZERO<RealT> ? 0 : ComponentT::evaluateResidual(*this);
      }

      int evaluateJacobian() override
      {
        interpolate();
        this->setScaledJacobian(weight_);
        return 0;
      }

    private:
      void interpolate()
      {
        if (cached_ != this->time())
        {
          weight_ = delay_.read(this->time(), {known_.getData(), known_.getSize()});
          cached_ = this->time();
        }
      }

      VectorFitT&                      fit_;
      SignalT&                         sum_;
      DelayT                           delay_;
      bool                             proper_, positive_;
      typename ComponentT::RealVectorT known_;
      RealT                            weight_{ONE<RealT>};
      std::optional<RealT>             cached_;
    };

    template <typename scalar_type, typename index_type>
    Propagation<scalar_type, index_type>::Propagation(const ModelDataT& data)
      : num_channels_(data.K)
    {
      this->setLayout({}, {}, {num_channels_}, {});
      this->uses_input_tolerances_ = true;
      sum_                         = &this->template addSubmodel<SignalT>("y", SignalData<RealT, IdxT>{num_channels_, false, {}});
      for (const auto& mode : data.modes)
      {
        modes_.push_back(&this->template addSubmodel<Mode>(std::format("mode{}", modes_.size() + 1), mode, *this));
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Propagation<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Propagation");
      checks.check(num_channels_ > 0, "K must be positive");
      checks.check(!modes_.empty(), "At least one mode is required");
      return checks;
    }

    template <typename scalar_type, typename index_type>
    int Propagation<scalar_type, index_type>::initialize(const InitialValue<RealT>& u, InitialValue<RealT>& y)
    {
      y.omega = u.omega;
      y.values.assign(num_channels_, {});
      for (auto* mode : modes_)
      {
        if (mode->initialize(u, y) != 0)
        {
          return 1;
        }
      }
      return y.initialize(sum_->y(SignalInternalVariables::s), sum_->yp(SignalInternalVariables::s));
    }

    template <typename scalar_type, typename index_type>
    int Propagation<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      auto tol = sum_->absoluteTolerance(SignalInternalVariables::s);
      for (IdxT k = 0; k < num_channels_; ++k)
      {
        tol[k] = this->externalTolerance(k);
      }
      return 0;
    }
  } // namespace EMT
} // namespace GridKit

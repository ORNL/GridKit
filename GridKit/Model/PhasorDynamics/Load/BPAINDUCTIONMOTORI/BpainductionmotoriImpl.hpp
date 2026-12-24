/**
 * @file BpainductionmotoriImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAINDUCTIONMOTORI load model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/Bpainductionmotori.hpp>
#include <GridKit/Model/PhasorDynamics/Load/BPAINDUCTIONMOTORI/BpainductionmotoriData.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct a BPAINDUCTIONMOTORI load from model data
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    Bpainductionmotori<scalar_type, index_type>::Bpainductionmotori(const ModelDataT& data)
      : monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);
      initializeMonitor();
      size_ = static_cast<IdxT>(Utilities::enum_size<BpainductionmotoriInternalVariables>());
    }

    template <typename scalar_type, typename index_type>
    Bpainductionmotori<scalar_type, index_type>::~Bpainductionmotori()
    {
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Allocate the model vectors
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::allocate()
    {
      if (!allocated_)
      {
        this->allocateVectors(size_);
      }
      auto size = static_cast<size_t>(size_);

      tag_.assign(size, false);
      variable_indices_.resize(size);
      residual_indices_.resize(size);

      wb_.resize(2);
      wb_.setToZero();
      h_.resize(2);
      h_.setToZero();

      for (IdxT j = 0; j < size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }

      allocated_ = true;
      return 0;
    }

    /**
     * @brief Validate the BPAINDUCTIONMOTORI configuration
     *
     * Operating-point feasibility is checked by initialize().
     *
     * @return The configuration checks; passed() when valid.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bpainductionmotori<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bpainductionmotori");

      bus_ports_.verify(checks);

      checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
      checks.check(Xs_ > ZERO<RealT> && Xm_ > ZERO<RealT> && Xr_ > ZERO<RealT> && Rr_ > ZERO<RealT>, "Xs, Xm, Xr, and Rr must be positive");
      checks.check(Emws_ > ZERO<RealT>, "Emws must be positive");

      return checks;
    }

    /**
     * @brief Initialize the steady state from the terminal current
     *
     * @return Zero on success; nonzero when the configuration or operating point is rejected.
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::initialize()
    {
      const auto OMEGA = static_cast<size_t>(BpainductionmotoriInternalVariables::OMEGA);
      const auto MIR   = static_cast<size_t>(BpainductionmotoriInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(BpainductionmotoriInternalVariables::MII);
      const auto IR    = static_cast<size_t>(BpainductionmotoriInternalVariables::IR);
      const auto II    = static_cast<size_t>(BpainductionmotoriInternalVariables::II);

      bool ret = this->verifyAndLog();
      if (!ret)
      {
        Log::error() << "Bpainductionmotori: cannot initialize with invalid configuration\n";
        return 1;
      }

      auto* y = y_.getData();

      const RealT vr = static_cast<RealT>(Vr());
      const RealT vi = static_cast<RealT>(Vi());
      const RealT ec = std::sqrt(vr * vr + vi * vi);
      const RealT ir = ir_;
      const RealT ii = ii_;

      ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii);
      if (!ret)
      {
        Log::error() << "Bpainductionmotori: initial values must be finite\n";
        return 1;
      }

      ret = ec > ZERO<RealT>;
      if (!ret)
      {
        Log::error() << "Bpainductionmotori: initial bus voltage must be nonzero\n";
        return 1;
      }

      const RealT p = this->toComponentBase(-(vr * ir + vi * ii));

      RealT mir{ZERO<RealT>};
      RealT mii{ZERO<RealT>};

      // Solve the steady-state circuit and return the active power
      auto power = [&](RealT slip) -> RealT
      {
        const RealT d  = Rr_ * Rr_ + slip * slip * Xr_ * Xr_;
        const RealT gr = slip * Rr_ / d;
        const RealT gi = -(slip * slip * Xr_ / d + ONE<RealT> / Xm_);
        const RealT g2 = gr * gr + gi * gi;
        const RealT zr = Rs_ + gr / g2;
        const RealT zi = Xs_ - gi / g2;
        const RealT z2 = zr * zr + zi * zi;

        mir = (vr * zr + vi * zi) / z2;
        mii = (vi * zr - vr * zi) / z2;
        return vr * mir + vi * mii;
      };

      ret = power(ZERO<RealT>) < p;
      if (!ret)
      {
        Log::error() << "Bpainductionmotori: initial active power must exceed the no-load loss\n";
        return 1;
      }

      constexpr RealT step  = static_cast<RealT>(1.0e-3);
      RealT           upper = step;
      while (upper < ONE<RealT> && power(upper) < p)
      {
        upper += step;
      }

      ret = upper < ONE<RealT>;
      if (!ret)
      {
        Log::error() << "Bpainductionmotori: initial active power must not exceed the pull-out power\n";
        return 1;
      }

      const RealT slip = bisect(upper - step, upper, [&](RealT value)
                                { return power(value) - p; });
      power(slip);

      const RealT speed = ONE<RealT> - slip;
      C_                = ONE<RealT> - A_ * speed * speed - B_ * speed;
      Tload_            = p - Rs_ * (mir * mir + mii * mii);
      Bsh_              = ((vi * mir - vr * mii) + this->toComponentBase(vi * ir - vr * ii)) / (ec * ec);
      const RealT omega = -slip;

      y[OMEGA] = omega;
      y[MIR]   = mir;
      y[MII]   = mii;
      y[IR]    = ir;
      y[II]    = ii;

      y_.setDataUpdated();
      yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

      // For DependencyTracking::Variable, set variable numbers
      if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
      {
        this->initializeDependencyTrackingVariableNumbers();
      }

      return 0;
    }

    /**
     * @brief Identify the differential variables
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::tagDifferentiable()
    {
      const auto OMEGA = static_cast<size_t>(BpainductionmotoriInternalVariables::OMEGA);

      std::fill(tag_.begin(), tag_.end(), false);
      tag_[OMEGA] = true;
      return 0;
    }

    /**
     * @brief Set every absolute tolerance to the solver relative tolerance
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      return 0;
    }

    /**
     * @brief Refresh the interface values and evaluate the residuals
     */
    template <typename scalar_type, typename index_type>
    int Bpainductionmotori<scalar_type, index_type>::evaluateResidual()
    {
      auto* wb = wb_.getData();
      wb[0]    = Vr();
      wb[1]    = Vi();

      const auto* y  = y_.getData();
      const auto* yp = yp_.getData();
      auto*       f  = f_.getData();

      evaluateInternalResidual(y, yp, wb, f);
      f_.setDataUpdated();

      auto* h = h_.getData();
      evaluateBusResidual(y, yp, wb, h);
      Ir() += h[0];
      Ii() += h[1];
      if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
      {
        bus->getResidual().setDataUpdated();
      }

      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* Bpainductionmotori<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /**
     * @brief Evaluate the internal residual
     *
     * The body is free of branches so sparse automatic differentiation sees a fixed structure.
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] f Internal residuals.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Bpainductionmotori<scalar_type, index_type>::evaluateInternalResidual(
        const ScalarT* y,
        const ScalarT* yp,
        const ScalarT* wb,
        ScalarT*       f)
    {
      const auto OMEGA = static_cast<size_t>(BpainductionmotoriInternalVariables::OMEGA);
      const auto MIR   = static_cast<size_t>(BpainductionmotoriInternalVariables::MIR);
      const auto MII   = static_cast<size_t>(BpainductionmotoriInternalVariables::MII);
      const auto IR    = static_cast<size_t>(BpainductionmotoriInternalVariables::IR);
      const auto II    = static_cast<size_t>(BpainductionmotoriInternalVariables::II);

      const ScalarT omega = y[OMEGA];
      const ScalarT mir   = y[MIR];
      const ScalarT mii   = y[MII];
      const ScalarT ir    = y[IR];
      const ScalarT ii    = y[II];

      const ScalarT omega_dot = yp[OMEGA];

      const ScalarT vr = wb[0];
      const ScalarT vi = wb[1];

      const ScalarT wr  = ONE<RealT> + omega;
      const ScalarT er  = vr - Rs_ * mir + Xs_ * mii;
      const ScalarT ei  = vi - Rs_ * mii - Xs_ * mir;
      const ScalarT irr = mir - ei / Xm_;
      const ScalarT iri = mii + er / Xm_;
      const ScalarT te  = er * irr + ei * iri;
      const ScalarT tm  = Tload_ * (A_ * wr * wr + B_ * wr + C_);

      f[OMEGA] = -omega_dot + (te - tm) / (TWO<RealT> * H_);
      f[MIR]   = omega * er + Rr_ * irr + omega * Xr_ * iri;
      f[MII]   = omega * ei + Rr_ * iri - omega * Xr_ * irr;
      f[IR]    = -this->toComponentBase(ir) - mir + Bsh_ * vi;
      f[II]    = -this->toComponentBase(ii) - mii - Bsh_ * vr;

      return 0;
    }

    /**
     * @brief Evaluate the terminal-current contribution to the bus
     *
     * @param[in] y Internal variables.
     * @param[in] yp Internal derivatives.
     * @param[in] wb Terminal-bus voltage components.
     * @param[out] h Bus-current contributions on system base.
     */
    template <typename scalar_type, typename index_type>
    __attribute__((always_inline)) inline int Bpainductionmotori<scalar_type, index_type>::evaluateBusResidual(
        const ScalarT*                  y,
        [[maybe_unused]] const ScalarT* yp,
        [[maybe_unused]] const ScalarT* wb,
        ScalarT*                        h)
    {
      const auto IR = static_cast<size_t>(BpainductionmotoriInternalVariables::IR);
      const auto II = static_cast<size_t>(BpainductionmotoriInternalVariables::II);

      h[0] = y[IR];
      h[1] = y[II];

      return 0;
    }

    //
    //  Private methods
    //

    /**
     * @brief Bisect a bracketed nondecreasing residual to machine rounding
     *
     * Used only by initialize().
     *
     * @param[in] a Lower endpoint.
     * @param[in] b Upper endpoint.
     * @param[in] residual Residual callable.
     * @return The endpoint with the smaller residual magnitude.
     */
    template <typename scalar_type, typename index_type>
    template <typename FuncT>
    typename Bpainductionmotori<scalar_type, index_type>::RealT Bpainductionmotori<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
    {
      while (true)
      {
        const RealT mid = std::midpoint(a, b);
        if (mid <= a || b <= mid)
        {
          break;
        }
        if (residual(mid) <= ZERO<RealT>)
        {
          a = mid;
        }
        else
        {
          b = mid;
        }
      }
      if (std::abs(residual(a)) <= std::abs(residual(b)))
      {
        return a;
      }
      return b;
    }

    /**
     * @brief Read the parameters out of the model data
     *
     * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
     *
     * @param[in] data Parameters and monitored-variable selections.
     */
    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Params       = typename ModelDataT::Parameters;
      using InitialValue = typename ModelDataT::InitialValues;

      const Model::InitialValueReader initial_values(data, "Bpainductionmotori");
      const Model::ParameterReader    reader(data, "Bpainductionmotori");

      ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
      ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
      mva_  = reader.readReal(Params::mva).value_or(mva_);
      Rs_   = reader.readNonNegative(Params::Rs).value_or(Rs_);
      Xs_   = reader.readReal(Params::Xs).value_or(Xs_);
      Xm_   = reader.readReal(Params::Xm).value_or(Xm_);
      Rr_   = reader.readReal(Params::Rr).value_or(Rr_);
      Xr_   = reader.readReal(Params::Xr).value_or(Xr_);
      Emws_ = reader.readReal(Params::Emws).value_or(Emws_);
      A_    = reader.readReal(Params::A).value_or(A_);
      B_    = reader.readReal(Params::B).value_or(B_);

      setDerivedParameters();
    }

    /**
     * @brief Bind the monitorable variables
     */
    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::initializeMonitor()
    {
      using Variable = typename ModelDataT::MonitorableVariables;

      monitor_->set(Variable::ir, [this]
                    { return y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::IR)]; });
      monitor_->set(Variable::ii, [this]
                    { return y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::II)]; });
      monitor_->set(Variable::p, [this]
                    { return Vr() * y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::II)]; });
      monitor_->set(Variable::q, [this]
                    { return Vi() * y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::IR)] - Vr() * y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::II)]; });
      monitor_->set(Variable::omega, [this]
                    { return y_.getData()[static_cast<size_t>(BpainductionmotoriInternalVariables::OMEGA)]; });
    }

    /**
     * @brief Resolve the parameter-derived constants
     */
    template <typename scalar_type, typename index_type>
    void Bpainductionmotori<scalar_type, index_type>::setDerivedParameters()
    {
      this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

      H_ = Emws_ / mva_;
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Bpainductionmotori<scalar_type, index_type>::Vr()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Bpainductionmotori<scalar_type, index_type>::Vi()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Bpainductionmotori<scalar_type, index_type>::Ir()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
    }

    template <typename scalar_type, typename index_type>
    scalar_type& Bpainductionmotori<scalar_type, index_type>::Ii()
    {
      return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
    }
  } // namespace PhasorDynamics
} // namespace GridKit

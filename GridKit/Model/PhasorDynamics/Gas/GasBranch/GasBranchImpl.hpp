/**
 * @file GasBranchImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the gas branch (pipe) model.
 */
#pragma once

#include <cmath>
#include <numbers>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Gas/GasBranch/GasBranch.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Gas
    {
      /**
       * @brief Construct a gas branch
       *
       * Model size:
       * - Number of equations = 2N - 1
       * - Number of internal variables = 2N - 1
       *
       * @param bus1 - bus-1 terminal
       * @param bus2 - bus-2 terminal
       * @param data - gas branch parameters and monitored-variable selections
       */
      template <typename scalar_type, typename index_type>
      GasBranch<scalar_type, index_type>::GasBranch(GasBusT* bus1, GasBusT* bus2, const ModelDataT& data)
        : bus1_(bus1),
          bus2_(bus2),
          monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        setDerivedParams();

        size_ = 2 * N_ - 1;
      }

      template <typename scalar_type, typename index_type>
      GasBranch<scalar_type, index_type>::~GasBranch()
      {
      }

      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      void GasBranch<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader parameters(data, "GasBranch");

        L_      = parameters.readReal(Parameter::L).value_or(L_);
        D_      = parameters.readReal(Parameter::D).value_or(D_);
        lambda_ = parameters.readReal(Parameter::lambda).value_or(lambda_);
        a_      = parameters.readReal(Parameter::a).value_or(a_);
        b1_     = parameters.readReal(Parameter::b1).value_or(b1_);
        b2_     = parameters.readReal(Parameter::b2).value_or(b2_);
        dxmax_  = parameters.readReal(Parameter::dxmax).value_or(dxmax_);
      }

      /**
       * @brief Segment count, segment length, and pipe area
       */
      template <typename scalar_type, typename index_type>
      void GasBranch<scalar_type, index_type>::setDerivedParams()
      {
        // verify() rejects the parameters that leave N at its minimum
        N_ = 1;
        if (L_ > ZERO<RealT> && dxmax_ > ZERO<RealT>)
        {
          N_ = static_cast<IdxT>(std::ceil(L_ / dxmax_));
        }
        dx_ = L_ / static_cast<RealT>(N_);
        A_  = std::numbers::pi_v<RealT> * D_ * D_ / FOUR<RealT>;
      }

      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        initial_pressure_.resize(static_cast<size_t>(N_ - 1));
        wb_.resize(2);
        wbp_.resize(2);
        h_.resize(2);

        allocated_ = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks GasBranch<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("GasBranch");

        checks.check(bus1_ != nullptr, "bus1 pointer is null");
        checks.check(bus2_ != nullptr, "bus2 pointer is null");

        checks.check(std::isfinite(L_) && L_ > ZERO<RealT>, "L must be finite and positive");
        checks.check(std::isfinite(D_) && D_ > ZERO<RealT>, "D must be finite and positive");
        checks.check(std::isfinite(lambda_) && lambda_ > ZERO<RealT>,
                     "lambda must be finite and positive");
        checks.check(std::isfinite(a_) && a_ > ZERO<RealT>, "a must be finite and positive");
        checks.check(std::isfinite(b1_) && b1_ > ZERO<RealT>, "b1 must be finite and positive");
        checks.check(std::isfinite(b2_) && b2_ >= ZERO<RealT>, "b2 must be finite and nonnegative");
        checks.check(std::isfinite(dxmax_) && dxmax_ > ZERO<RealT>,
                     "dxmax must be finite and positive");

        return checks;
      }

      /**
       * @brief Initialize to the steady flow between the terminal pressures
       */
      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }

        const ScalarT p0 = bus1_->p();
        const ScalarT pN = bus2_->p();
        if (p0 <= ZERO<RealT> || pN <= ZERO<RealT>)
        {
          Log::error() << "GasBranch: terminal-bus pressures must be positive\n";
          return 1;
        }

        // In steady flow the potential falls linearly along the pipe
        const ScalarT drop = (p0 - pN) * meanDensity(p0, pN);
        ScalarT       phi  = std::sqrt(TWO<RealT> * D_ * std::abs(drop) / (lambda_ * L_));
        if (drop < ZERO<RealT>)
        {
          phi = -phi;
        }

        auto* y  = y_.getData();
        auto* yp = yp_.getData();
        for (IdxT j = 1; j < N_; ++j)
        {
          const IdxT    i                           = pIndex(j);
          const ScalarT target                      = potential(p0) - static_cast<RealT>(j) / static_cast<RealT>(N_) * drop;
          initial_pressure_[static_cast<size_t>(i)] = static_cast<RealT>(pressureAtPotential(target));
          y[i]                                      = ZERO<RealT>;
        }
        for (IdxT k = 1; k <= N_; ++k)
        {
          y[phiIndex(k)] = phi;
        }
        for (IdxT i = 0; i < size_; ++i)
        {
          yp[i] = ZERO<RealT>;
        }

        y_.setDataUpdated();
        yp_.setDataUpdated();

        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::tagDifferentiable()
      {
        for (IdxT i = 0; i < size_; ++i)
        {
          tag_[static_cast<size_t>(i)] = true;
        }
        return 0;
      }

      /**
       * @brief Tolerances for pressure deviation [MPa] and sonic mass flux
       *
       * A pipe without flow then keeps the same flux tolerance as one with flow.
       */
      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        const RealT p_ref   = HALF<RealT> * static_cast<RealT>(bus1_->p() + bus2_->p());
        const RealT phi_ref = p_ref * (b1_ + b2_ * p_ref) / a_;

        auto* abs_tol = abs_tol_.getData();
        for (IdxT j = 1; j < N_; ++j)
        {
          abs_tol[pIndex(j)] = static_cast<ScalarT>(PRESSURE_ABS_TOL_PA / PASCALS_PER_MPA);
        }
        for (IdxT k = 1; k <= N_; ++k)
        {
          abs_tol[phiIndex(k)] = static_cast<ScalarT>(rel_tol * phi_ref);
        }
        return 0;
      }

      /// Local index of the pressure at interior node j
      template <typename scalar_type, typename index_type>
      index_type GasBranch<scalar_type, index_type>::pIndex(IdxT j) const
      {
        return j - 1;
      }

      /// Local index of the mass flux in segment k
      template <typename scalar_type, typename index_type>
      index_type GasBranch<scalar_type, index_type>::phiIndex(IdxT k) const
      {
        return N_ + k - 2;
      }

      /// Pressure at node j; nodes 0 and N are the bus pressures
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::nodePressure(IdxT j, const ScalarT* y, const ScalarT* wb) const
      {
        if (j == 0)
        {
          return wb[0];
        }
        if (j == N_)
        {
          return wb[1];
        }
        return initial_pressure_[static_cast<size_t>(pIndex(j))] + PASCALS_PER_MPA * y[pIndex(j)];
      }

      /// Gas density at pressure p
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::density(ScalarT p) const
      {
        return p * (b1_ + b2_ * p) / (a_ * a_);
      }

      /// Derivative of the density with respect to pressure
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::densitySlope(ScalarT p) const
      {
        return (b1_ + TWO<RealT> * b2_ * p) / (a_ * a_);
      }

      /// Mean of the density over the pressures between p_from and p_to
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::meanDensity(ScalarT p_from, ScalarT p_to) const
      {
        return (HALF<RealT> * b1_ * (p_from + p_to)
                + b2_ * (p_from * p_from + p_from * p_to + p_to * p_to) / THREE<RealT>)
               / (a_ * a_);
      }

      /// Integral of the density over pressure from zero to p
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::potential(ScalarT p) const
      {
        return p * p * (HALF<RealT> * b1_ + b2_ * p / THREE<RealT>) / (a_ * a_);
      }

      /**
       * @brief Pressure with the target potential, by Newton's method from the
       * ideal-gas root
       *
       * The potential is convex for b2 >= 0, so the iterates fall to the root
       * and stop falling once they reach it.
       */
      template <typename scalar_type, typename index_type>
      scalar_type GasBranch<scalar_type, index_type>::pressureAtPotential(ScalarT target) const
      {
        ScalarT p    = std::sqrt(TWO<RealT> * a_ * a_ * target / b1_);
        ScalarT next = p - (potential(p) - target) / density(p);
        while (next < p)
        {
          p    = next;
          next = p - (potential(p) - target) / density(p);
        }
        return p;
      }

      /// Read the bus pressures and their derivatives; a fixed-pressure bus has none
      template <typename scalar_type, typename index_type>
      void GasBranch<scalar_type, index_type>::gatherBusValues()
      {
        auto* wb  = wb_.getData();
        auto* wbp = wbp_.getData();

        wb[0] = bus1_->p();
        wb[1] = bus2_->p();

        wbp[0] = bus1_->pressureDerivative();
        wbp[1] = bus2_->pressureDerivative();
      }

      /**
       * @brief Node continuity and segment momentum
       */
      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::evaluateInternalResidual(const ScalarT* y,
                                                                       const ScalarT* yp,
                                                                       const ScalarT* wb,
                                                                       ScalarT*       f)
      {
        for (IdxT j = 1; j < N_; ++j)
        {
          f[pIndex(j)] = -yp[pIndex(j)]
                         + (y[phiIndex(j)] - y[phiIndex(j + 1)]) / (PASCALS_PER_MPA * densitySlope(nodePressure(j, y, wb)) * dx_);
        }

        for (IdxT k = 1; k <= N_; ++k)
        {
          const ScalarT p_from = nodePressure(k - 1, y, wb);
          const ScalarT p_to   = nodePressure(k, y, wb);
          const ScalarT phi    = y[phiIndex(k)];

          f[phiIndex(k)] = -yp[phiIndex(k)] + (p_from - p_to) / dx_
                           - lambda_ / (TWO<RealT> * D_) * phi * std::abs(phi) / meanDensity(p_from, p_to);
        }

        return 0;
      }

      /**
       * @brief Terminal mass flows, including the half-segment storage at each end
       */
      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::evaluateBusResidual(const ScalarT* y,
                                                                  const ScalarT* wb,
                                                                  const ScalarT* wbp,
                                                                  ScalarT*       h)
      {
        const RealT half_volume = HALF<RealT> * A_ * dx_;

        h[0] = -A_ * y[phiIndex(1)] - half_volume * densitySlope(wb[0]) * wbp[0];
        h[1] = A_ * y[phiIndex(N_)] - half_volume * densitySlope(wb[1]) * wbp[1];

        return 0;
      }

      /**
       * @brief Evaluate the pipe residual and add the terminal mass flows to the buses
       */
      template <typename scalar_type, typename index_type>
      int GasBranch<scalar_type, index_type>::evaluateResidual()
      {
        gatherBusValues();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();
        evaluateInternalResidual(y, yp, wb_.getData(), f);
        evaluateBusResidual(y, wb_.getData(), wbp_.getData(), h);

        bus1_->q() += h[0];
        bus2_->q() += h[1];

        if (bus1_->size() > 0)
        {
          bus1_->getResidual().setDataUpdated();
        }
        if (bus2_->size() > 0)
        {
          bus2_->getResidual().setDataUpdated();
        }
        f_.setDataUpdated();

        return 0;
      }

      /// Global row of a bus balance; a fixed-pressure bus has none
      template <typename scalar_type, typename index_type>
      index_type GasBranch<scalar_type, index_type>::busRow(GasBusT* bus)
      {
        if (bus->size() == 0)
        {
          return INVALID_INDEX<IdxT>;
        }
        return bus->getResidualIndex(0);
      }

      /// Global column of a bus pressure; a fixed-pressure bus has none
      template <typename scalar_type, typename index_type>
      index_type GasBranch<scalar_type, index_type>::busColumn(GasBusT* bus)
      {
        if (bus->size() == 0)
        {
          return INVALID_INDEX<IdxT>;
        }
        return bus->getVariableIndex(0);
      }

      /// Global column of the pressure at node j
      template <typename scalar_type, typename index_type>
      index_type GasBranch<scalar_type, index_type>::nodeColumn(IdxT j)
      {
        if (j == 0)
        {
          return busColumn(bus1_);
        }
        if (j == N_)
        {
          return busColumn(bus2_);
        }
        return this->getVariableIndex(pIndex(j));
      }

      /// Store one Jacobian entry; entries of a fixed-pressure bus are dropped
      template <typename scalar_type, typename index_type>
      void GasBranch<scalar_type, index_type>::addEntry(IdxT row, IdxT column, RealT value)
      {
        if (row == INVALID_INDEX<IdxT> || column == INVALID_INDEX<IdxT>)
        {
          return;
        }

        J_rows_buffer_[nnz_] = row;
        J_cols_buffer_[nnz_] = column;
        J_vals_buffer_[nnz_] = value;
        ++nnz_;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* GasBranch<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void GasBranch<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::q1, [this]
                      {
                        ScalarT h[2];
                        gatherBusValues();
                        evaluateBusResidual(y_.getData(), wb_.getData(), wbp_.getData(), h);
                        return h[0]; });
        monitor_->set(Variable::q2, [this]
                      {
                        ScalarT h[2];
                        gatherBusValues();
                        evaluateBusResidual(y_.getData(), wb_.getData(), wbp_.getData(), h);
                        return h[1]; });
        monitor_->set(Variable::linepack, [this]
                      {
                        gatherBusValues();
                        const auto* y           = y_.getData();
                        const auto* wb          = wb_.getData();
                        ScalarT     density_sum = HALF<RealT> * (density(wb[0]) + density(wb[1]));
                        for (IdxT j = 1; j < N_; ++j)
                        {
                          density_sum += density(nodePressure(j, y, wb));
                        }
                        return A_ * dx_ * density_sum; });
      }
    } // namespace Gas
  } // namespace PhasorDynamics
} // namespace GridKit

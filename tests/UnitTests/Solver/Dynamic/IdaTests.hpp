#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
#include <GridKit/Solver/Dynamic/ParallelVector.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

using AnalysisManager::Sundials::Ida;

namespace GridKit
{
  namespace Model
  {
    template <class ScalarT, typename IdxT>
    class NullEvaluator : public Model::Evaluator<ScalarT, IdxT>
    {
    public:
      using RealT   = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using VectorT = typename Model::Evaluator<ScalarT, IdxT>::VectorT;

      NullEvaluator()
      {
      }

      int allocate() override
      {
        if (!allocated_)
        {
          allocateVectors(size());
          allocated_ = true;
        }
        return 0;
      }

      int initialize() override
      {
        if (!allocated_)
        {
          allocate();
        }

        auto* y       = y_.getData();
        auto* yp      = yp_.getData();
        auto* abs_tol = abs_tol_.getData();
        auto* f       = f_.getData();

        y[0]       = 0.0;
        yp[0]      = 0.0;
        tag_       = {false};
        abs_tol[0] = 0.0;
        f[0]       = 0.0;
        y_.setDataUpdated();
        yp_.setDataUpdated();
        abs_tol_.setDataUpdated();
        f_.setDataUpdated();
        return 0;
      }

      IdxT size() override
      {
        return 1;
      }

      IdxT nnz() override
      {
        return csr_jac_ ? csr_jac_->getNnz() : 0;
      }

      bool hasJacobian() override
      {
        return csr_jac_ != nullptr;
      }

      IdxT sizeQuadrature() override
      {
        return 0;
      }

      IdxT sizeParams() override
      {
        return 0;
      }

      int tagDifferentiable() override
      {
        return 0;
      }

      int setAbsoluteTolerance(RealT rel_tol) override
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      int evaluateResidual() override
      {
        auto*       f = f_.getData();
        const auto* y = y_.getData();
        f[0]          = y[0];
        f_.setDataUpdated();
        return 0;
      }

      int evaluateJacobian() override
      {
        return 0;
      }

      int evaluateIntegrand() override
      {
        return 0;
      }

      int initializeAdjoint() override
      {
        return 0;
      }

      int evaluateAdjointResidual() override
      {
        return 0;
      }

      int evaluateAdjointIntegrand() override
      {
        return 0;
      }

      void updateTime([[maybe_unused]] RealT t, [[maybe_unused]] RealT a) override
      {
      }

      VectorT& y() override
      {
        return y_;
      }

      const VectorT& y() const override
      {
        return y_;
      }

      VectorT& yp() override
      {
        return yp_;
      }

      const VectorT& yp() const override
      {
        return yp_;
      }

      std::vector<bool>& tag() override
      {
        return tag_;
      }

      const std::vector<bool>& tag() const override
      {
        return tag_;
      }

      VectorT& absoluteTolerance() override
      {
        return abs_tol_;
      }

      const VectorT& absoluteTolerance() const override
      {
        return abs_tol_;
      }

      VectorT& yB() override
      {
        return yB_;
      }

      const VectorT& yB() const override
      {
        return yB_;
      }

      VectorT& ypB() override
      {
        return ypB_;
      }

      const VectorT& ypB() const override
      {
        return ypB_;
      }

      VectorT& param() override
      {
        return param_;
      }

      const VectorT& param() const override
      {
        return param_;
      }

      VectorT& param_up() override
      {
        return param_up_;
      }

      const VectorT& param_up() const override
      {
        return param_up_;
      }

      VectorT& param_lo() override
      {
        return param_lo_;
      }

      const VectorT& param_lo() const override
      {
        return param_lo_;
      }

      VectorT& getResidual() override
      {
        return f_;
      }

      const VectorT& getResidual() const override
      {
        return f_;
      }

      GridKit::LinearAlgebra::CsrMatrix<RealT, IdxT>* getCsrJacobian() const override
      {
        return csr_jac_;
      }

      VectorT& getIntegrand() override
      {
        return g_;
      }

      const VectorT& getIntegrand() const override
      {
        return g_;
      }

      VectorT& getAdjointResidual() override
      {
        return fB_;
      }

      const VectorT& getAdjointResidual() const override
      {
        return fB_;
      }

      VectorT& getAdjointIntegrand() override
      {
        return gB_;
      }

      const VectorT& getAdjointIntegrand() const override
      {
        return gB_;
      }

      IdxT getIDcomponent()
      {
        return 0;
      }

    protected:
      void allocateVectors(IdxT n)
      {
        y_.resize(n);
        yp_.resize(n);
        f_.resize(n);
        abs_tol_.resize(n);
      }

      VectorT           y_;
      VectorT           yp_;
      std::vector<bool> tag_;
      VectorT           abs_tol_;
      VectorT           f_;
      VectorT           g_;

      VectorT yB_;
      VectorT ypB_;
      VectorT fB_;
      VectorT gB_;

      GridKit::LinearAlgebra::CsrMatrix<RealT, IdxT>* csr_jac_{nullptr};

      VectorT param_;
      VectorT param_up_;
      VectorT param_lo_;

      bool allocated_{false};
    };

    template <class ScalarT, typename IdxT>
    class AlgebraicErrorControlEvaluator : public NullEvaluator<ScalarT, IdxT>
    {
    protected:
      using NullEvaluator<ScalarT, IdxT>::allocated_;
      using NullEvaluator<ScalarT, IdxT>::y_;
      using NullEvaluator<ScalarT, IdxT>::yp_;
      using NullEvaluator<ScalarT, IdxT>::abs_tol_;
      using NullEvaluator<ScalarT, IdxT>::tag_;
      using NullEvaluator<ScalarT, IdxT>::f_;

    public:
      using RealT = typename NullEvaluator<ScalarT, IdxT>::RealT;

      int initialize() override
      {
        if (!allocated_)
        {
          this->allocate();
        }

        auto* y       = y_.getData();
        auto* yp      = yp_.getData();
        auto* abs_tol = abs_tol_.getData();
        auto* f       = f_.getData();

        y[0]       = 0.0;
        y[1]       = 0.0;
        yp[0]      = 0.0;
        yp[1]      = 0.0;
        tag_       = {true, false};
        abs_tol[0] = 0.0;
        abs_tol[1] = 0.0;
        f[0]       = 0.0;
        f[1]       = 0.0;
        t_         = 0.0;
        y_.setDataUpdated();
        yp_.setDataUpdated();
        abs_tol_.setDataUpdated();
        f_.setDataUpdated();
        return 0;
      }

      IdxT size() override
      {
        return 2;
      }

      int evaluateResidual() override
      {
        static constexpr RealT OMEGA = 100.0;
        auto*                  f     = f_.getData();
        const auto*            y     = y_.getData();
        const auto*            yp    = yp_.getData();

        f[0] = yp[0];
        f[1] = y[1] - std::sin(OMEGA * t_);
        f_.setDataUpdated();
        return 0;
      }

      void updateTime(RealT t, [[maybe_unused]] RealT a) override
      {
        t_ = t;
      }

    private:
      RealT t_{};
    };

    /// A cubic constraint that sin(100 t) satisfies, and the times of the monitor output.
    template <class ScalarT, typename IdxT>
    class CubicConstraintEvaluator : public AlgebraicErrorControlEvaluator<ScalarT, IdxT>
    {
    protected:
      using NullEvaluator<ScalarT, IdxT>::y_;
      using NullEvaluator<ScalarT, IdxT>::yp_;
      using NullEvaluator<ScalarT, IdxT>::f_;

    public:
      using RealT = typename NullEvaluator<ScalarT, IdxT>::RealT;

      int evaluateResidual() override
      {
        static constexpr RealT OMEGA = 100.0;
        const RealT            x     = std::sin(OMEGA * time_);
        const auto*            y     = y_.getData();
        auto*                  f     = f_.getData();

        f[0] = yp_.getData()[0];
        f[1] = y[1] + y[1] * y[1] * y[1] - x - x * x * x;
        f_.setDataUpdated();
        return 0;
      }

      void updateTime(RealT t, [[maybe_unused]] RealT a) override
      {
        time_ = t;
      }

      bool monitoring() const override
      {
        return true;
      }

      void printMonitoredVariables() const override
      {
        output_times_.push_back(time_);
      }

      const std::vector<RealT>& outputTimes() const
      {
        return output_times_;
      }

    private:
      RealT                      time_{};
      mutable std::vector<RealT> output_times_;
    };

    template <class ScalarT, typename IdxT>
    class ConsistentICTypeEvaluator : public NullEvaluator<ScalarT, IdxT>
    {
    protected:
      using NullEvaluator<ScalarT, IdxT>::allocated_;
      using NullEvaluator<ScalarT, IdxT>::y_;
      using NullEvaluator<ScalarT, IdxT>::yp_;
      using NullEvaluator<ScalarT, IdxT>::abs_tol_;
      using NullEvaluator<ScalarT, IdxT>::tag_;
      using NullEvaluator<ScalarT, IdxT>::f_;

    public:
      ConsistentICTypeEvaluator() = default;

      explicit ConsistentICTypeEvaluator(bool steady_state)
        : steady_state_(steady_state)
      {
      }

      int initialize() override
      {
        if (!allocated_)
        {
          this->allocate();
        }

        auto* y       = y_.getData();
        auto* yp      = yp_.getData();
        auto* abs_tol = abs_tol_.getData();
        auto* f       = f_.getData();

        y[0]       = 0.0;
        y[1]       = 10.0;
        yp[0]      = steady_state_ ? 0.0 : 2.0; // Purposefully inconsistent guess for non-steady-state case.
        yp[1]      = 0.0;
        tag_       = {true, false};
        abs_tol[0] = 0.0;
        abs_tol[1] = 0.0;
        f[0]       = 0.0;
        f[1]       = 0.0;
        y_.setDataUpdated();
        yp_.setDataUpdated();
        abs_tol_.setDataUpdated();
        f_.setDataUpdated();
        return 0;
      }

      IdxT size() override
      {
        return 2;
      }

      int evaluateResidual() override
      {
        auto*       f  = f_.getData();
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();

        f[0] = yp[0] + y[0] + y[1] - 1.0;
        f[1] = y[1] - y[0];
        f_.setDataUpdated();
        return 0;
      }

    private:
      bool steady_state_{false};
    };
  } // namespace Model

  namespace Testing
  {
    template <class ScalarT, typename IdxT>
    class IdaTests
    {
    public:
      /// One active entry still uses the full SUNDIALS WRMS denominator.
      TestOutcome vectorKernels()
      {
        TestStatus success = true;
        SUNContext context{};
        success                    *= SUNContext_Create(SUN_COMM_NULL, &context) == SUN_SUCCESS;
        constexpr sunindextype   n  = 131073;
        std::vector<sunrealtype> values(n);
        values.back()  = 2.;
        auto small     = AnalysisManager::Sundials::makeParallelVector(1, values.data(), context);
        success       *= small && N_VGetArrayPointer(small) == values.data();
        N_VDestroy(small);
        auto x    = AnalysisManager::Sundials::makeParallelVector(n, values.data(), context);
        auto w    = N_VClone(x);
        auto mask = N_VClone(x);
        N_VConst(3., w);
        N_VScale(0.5, x, mask);
        success *= isEqual(N_VWrmsNorm(x, w), 6. / std::sqrt(n));
        success *= isEqual(N_VWrmsNormMask(x, w, mask), 6. / std::sqrt(n));
        N_VLinearSum(1., x, -2., mask, w);
        success *= N_VMaxNorm(w) == 0.;
        N_VDestroy(mask);
        N_VDestroy(w);
        N_VDestroy(x);
        SUNContext_Free(&context);
        return success.report(__func__);
      }

      /// IDA retries a positive callback status and stops on a negative one.
      TestOutcome callbackFailures()
      {
        using EvaluatorT = Model::NullEvaluator<ScalarT, IdxT>;
        using AnalysisManager::Sundials::SundialsException;

        TestStatus success = true;

        const auto checkStatus = [&](auto& model)
        {
          Ida<ScalarT, IdxT> ida(&model);
          ida.configureSimulation();
          ida.initializeSimulation(0.0, false);
          model.status  = 1;
          success      *= ida.runSimulation(1.0) == 0;
          success      *= ida.getStats().num_nonlinear_convergence_fails_ > 0;

          ida.initializeSimulation(0.0, false);
          model.status  = -1;
          success      *= throws<SundialsException>([&]
                                               { ida.runSimulation(1.0); });
          success      *= ida.getStats().num_steps_ == 0;
        };

        struct ResidualFailure : EvaluatorT
        {
          int status{};

          int evaluateResidual() override
          {
            EvaluatorT::evaluateResidual();
            return std::exchange(status, 0);
          }
        } residual;

        checkStatus(residual);

#ifdef GRIDKIT_ENABLE_SUNDIALS_SPARSE
        struct JacobianFailure : EvaluatorT
        {
          int status{};

          JacobianFailure()
          {
            // Supply the exact Jacobian of f = y so only the callback status can fail.
            using RealT        = typename EvaluatorT::RealT;
            const IdxT  rows[] = {0, 1};
            const IdxT  col    = 0;
            const RealT value  = 1.0;
            jacobian_.copyDataFrom(rows, &col, &value, memory::HOST, memory::HOST);
            this->csr_jac_ = &jacobian_;
          }

          int evaluateJacobian() override
          {
            return std::exchange(status, 0);
          }

          typename EvaluatorT::CsrMatrixT jacobian_{1, 1, 1};
        } jacobian;

        checkStatus(jacobian);
#endif
        return success.report(__func__);
      }

      TestOutcome callback()
      {
        const unsigned n_steps = 100;
        TestStatus     success = true;

        Model::NullEvaluator<ScalarT, IdxT> model;

        Ida<double, size_t> ida(&model);
        ida.configureSimulation();

        unsigned observed_steps = 0;
        auto     output_cb      = [&]([[maybe_unused]] double t)
        {
          observed_steps++;
        };

        ida.initializeSimulation(0.0, false);
        ida.runSimulation(1.0, 1.0 / n_steps, output_cb);

        success *= (observed_steps == n_steps);

        return success.report(__func__);
      }

      /// A step on the flank cancels the delayed peak before IDA needs to stop there.
      TestOutcome delayedTurn()
      {
        using RealT = typename ScalarTraits<ScalarT>::RealT;

        struct History : Model::NullEvaluator<ScalarT, IdxT>
        {
          RealT              arrival{std::numeric_limits<RealT>::infinity()};
          bool               cancel{false};
          std::vector<RealT> times;

          bool hasHistory() const override
          {
            return true;
          }

          RealT nextArrival() const override
          {
            return arrival;
          }

          void acceptStep(RealT t, bool restart) override
          {
            if (!restart)
            {
              times.push_back(t);
              if (cancel && times.size() == 2)
                arrival = std::numeric_limits<RealT>::infinity();
            }
          }

          bool applyArrival(RealT) override
          {
            arrival = std::numeric_limits<RealT>::infinity();
            return false;
          }
        };

        const auto solve = [](History& model)
        {
          Ida<ScalarT, IdxT> ida(&model);
          ida.configureSimulation();
          ida.initializeSimulation(0., false);
          ida.runSimulation(1.);
        };

        History reference;
        solve(reference);
        TestStatus success = reference.times.size() >= 3;
        if (reference.times.size() < 3)
          return success.report(__func__);

        // The second step cannot reach the peak. The third one would pass it.
        const RealT peak = (reference.times[1] + reference.times[2]) / 2;
        History     canceled;
        canceled.arrival = peak;
        canceled.cancel  = true;
        solve(canceled);
        success *= canceled.times == reference.times;

        History pending;
        pending.arrival = peak;
        solve(pending);
        success *= pending.times.size() >= 3 && isEqual(pending.times[2], peak);
        success *= std::isinf(pending.arrival);
        return success.report(__func__);
      }

      TestOutcome dtMonitorZero()
      {
        TestStatus success = true;

        Model::NullEvaluator<ScalarT, IdxT> model;

        Ida<double, size_t> ida(&model);
        ida.configureSimulation();

        unsigned observed_steps = 0;
        double   observed_t     = 0.0;
        auto     output_cb      = [&](double t)
        {
          observed_steps++;
          observed_t = t;
        };

        ida.initializeSimulation(0.0, false);
        ida.runSimulation(1.0, 0.0, output_cb);

        success *= (observed_steps == 1);
        success *= (observed_t == 1.0);

        return success.report(__func__);
      }

      TestOutcome dtMonitorSuppressesEpsilonFinalStep()
      {
        TestStatus success = true;

        Model::NullEvaluator<ScalarT, IdxT> model;

        Ida<double, size_t> ida(&model);
        ida.configureSimulation();

        unsigned observed_steps = 0;
        double   observed_t     = 0.0;
        auto     output_cb      = [&](double t)
        {
          observed_steps++;
          observed_t = t;
        };

        const double tf = std::nextafter(1.0, 2.0);

        ida.initializeSimulation(0.0, false);
        ida.runSimulation(tf, 0.25, output_cb);

        success *= (observed_steps == 4);
        success *= (observed_t == tf);

        return success.report(__func__);
      }

      TestOutcome fixedStep()
      {
        const unsigned n_steps = 32;
        const double   tol     = 1.0e-6;
        TestStatus     success = true;

        Model::NullEvaluator<ScalarT, IdxT> model;

        Ida<double, size_t> ida(&model);
        ida.setFixedStep(1.0 / n_steps);
        ida.setTolerance(tol);
        ida.configureSimulation();

        // Fixed-step error-test scaling must not affect the tolerance used by
        // the model to construct its absolute-tolerance vector.
        success *= (model.absoluteTolerance().getData()[0] == tol);

        ida.initializeSimulation(0.0, false);
        ida.runSimulation(1.0);
        auto stats = ida.getStats();

        success *= (stats.num_steps_ == n_steps);

        return success.report(__func__);
      }

      TestOutcome suppressAlgebraicErrors()
      {
        TestStatus success = true;

        const auto countSteps = [](bool suppress_alg)
        {
          Model::AlgebraicErrorControlEvaluator<ScalarT, IdxT> model;

          Ida<ScalarT, IdxT> ida(&model);
          ida.setSuppressAlgebraicErrors(suppress_alg);
          ida.setTolerance(1.0e-6);
          ida.setMaxSteps(10000);
          ida.configureSimulation();

          ida.initializeSimulation(0.0, false);
          ida.runSimulation(1.0);

          return ida.getStats().num_steps_;
        };

        const auto unsuppressed_steps = countSteps(false);
        const auto suppressed_steps   = countSteps(true);

        success *= (suppressed_steps < unsuppressed_steps);

        return success.report(__func__);
      }

      /// With algebraic error suppression, Newton must still satisfy the constraint at each stop.
      TestOutcome algebraicStateAtStop()
      {
        static constexpr double REL_TOL = 1.0e-2;
        TestStatus              success = true;

        const auto largestError = [](auto& model)
        {
          Ida<ScalarT, IdxT> ida(&model);
          ida.setSuppressAlgebraicErrors(true);
          ida.setTolerance(REL_TOL);
          ida.configureSimulation();
          ida.initializeSimulation(0.0, false);

          double error = 0.0;
          for (const double time : {0.1, 0.2, 0.3, 0.4})
          {
            ida.setStopTime(time);
            ida.runSimulation(time);
            error = std::max(error, std::abs(model.y().getData()[1] - std::sin(100.0 * time)));
          }
          return error;
        };

        // The current matrix solves a linear constraint to rounding, at most 3.2e-15, and Newton a nonlinear one to the tolerance.
        Model::AlgebraicErrorControlEvaluator<ScalarT, IdxT> linear;
        Model::CubicConstraintEvaluator<ScalarT, IdxT>       cubic;
        success *= largestError(linear) <= 1.0e-14;
        success *= largestError(cubic) <= REL_TOL;

        return success.report(__func__);
      }

      /// A restart takes the values of the model and writes them, the output times count from it, and the statistics go on.
      TestOutcome restart()
      {
        TestStatus success = true;

        Model::CubicConstraintEvaluator<ScalarT, IdxT> model;
        Ida<ScalarT, IdxT>                             ida(&model);
        ida.setSuppressAlgebraicErrors(true);
        ida.setTolerance(1.0e-2);
        ida.configureSimulation();
        ida.initializeSimulation(0.0, false);
        ida.runSimulation(0.5, 0.25);

        const auto num_steps    = ida.getStats().num_steps_;
        model.y().getData()[0]  = 2.0;
        success                *= ida.restartSimulation(false) == 0;
        success                *= ida.getStats().num_steps_ == num_steps;

        ida.runSimulation(1.0, 0.375);
        success *= model.y().getData()[0] == 2.0;
        success *= model.outputTimes() == std::vector<ScalarT>{0.0, 0.25, 0.5, 0.5, 0.875, 1.0};

        return success.report(__func__);
      }

      /// The event and the next ordinary restart both enforce the algebraic constraint.
      TestOutcome eventRestart()
      {
        TestStatus success = true;
        for (double step : {0., 1.e-3})
        {
          Model::CubicConstraintEvaluator<ScalarT, IdxT> model;
          Ida<ScalarT, IdxT>                             ida(&model);
          ida.setFixedStep(step);
          ida.setTolerance(1.e-3);
          ida.configureSimulation();
          ida.initializeSimulation(0., false);

          // The second request exercises the roundoff floor with only two states.
          for (double tol : {1.e-7, 1.e-20})
          {
            model.y().getData()[1]  = 0.01;
            success                *= ida.restartSimulation(true, tol) == 0;
            success                *= std::abs(model.y().getData()[1]) < 1.e-9;
          }
          model.y().getData()[1]  = 0.01;
          success                *= ida.restartSimulation(true) == 0;
          success                *= std::abs(model.y().getData()[1]) < 1.e-5;
          ida.runSimulation(0.002);
          success *= ida.reached(0.002) && !ida.reached(0.003);
        }
        return success.report(__func__);
      }

      TestOutcome consistentICType()
      {
        TestStatus success = true;

        using RealT = typename ScalarTraits<ScalarT>::RealT;

        // If the tolerances are too tight, a finite difference approximation to the Jacobian
        // cannot be generated, and initialization will fail with bad initial guesses.
        static constexpr auto tol = 100.0 * std::numeric_limits<RealT>::epsilon();

        // IdaConsistentICType::YA_YDP with non-steady-state initial guess for the derivatives
        {
          Model::ConsistentICTypeEvaluator<ScalarT, IdxT> model(false);

          Ida<ScalarT, IdxT> ida(&model);
          ida.setConsistentICType(AnalysisManager::Sundials::IdaConsistentICType::YA_YDP);
          ida.setTolerance(tol);
          ida.configureSimulation();
          ida.initializeSimulation(0.0);

          success *= isEqual(model.yp().getData()[0], 1.0, tol);
          success *= isEqual(model.yp().getData()[1], 0.0, tol);
          success *= isEqual(model.y().getData()[0], 0.0, tol);
          success *= isEqual(model.y().getData()[1], 0.0, tol);
        }

        // IdaConsistentICType::Y with steady-state initial guess for the derivatives
        {
          Model::ConsistentICTypeEvaluator<ScalarT, IdxT> model(true);

          Ida<ScalarT, IdxT> ida(&model);
          ida.setConsistentICType(AnalysisManager::Sundials::IdaConsistentICType::Y);
          ida.setTolerance(tol);
          ida.configureSimulation();
          ida.initializeSimulation(0.0);

          success *= isEqual(model.yp().getData()[0], 0.0, tol);
          success *= isEqual(model.yp().getData()[1], 0.0, tol);
          success *= isEqual(model.y().getData()[0], 0.5, tol);
          success *= isEqual(model.y().getData()[1], 0.5, tol);
        }

        {
          Model::NullEvaluator<ScalarT, IdxT> model;

          Ida<ScalarT, IdxT> ida(&model);
          ida.setConsistentICType(AnalysisManager::Sundials::IdaConsistentICType::Y);
          ida.configureSimulation();
          ida.initializeSimulation(0.0);

          success *= isEqual(model.y().getData()[0], 0.0);
        }

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit

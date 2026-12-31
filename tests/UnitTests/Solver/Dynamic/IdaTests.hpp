#include <algorithm>
#include <cmath>
#include <sstream>

#include <idas/idas.h>
#include <nlohmann/json.hpp>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Solver/Dynamic/Ida.hpp>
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
        return 0;
      }

      bool hasJacobian() override
      {
        return false;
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

      GridKit::LinearAlgebra::CsrMatrix<RealT, IdxT>* csr_jac_;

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

      TestOutcome solverMonitor()
      {
        using Format = Model::VariableMonitorFormat;

        TestStatus success = true;
        using Sampling     = AnalysisManager::SolverSelection::Sampling;
        for (auto sampling : {Sampling::OUTPUT, Sampling::ACCEPTED_STEP})
        {
          Model::NullEvaluator<ScalarT, IdxT> model;
          std::ostringstream                  output, csv;
          Ida<ScalarT, IdxT>                  ida(&model);
          success *= ida.addMonitorSink({.sink     = {.format = Format::JSON, .stream = output},
                                         .monitors = {{"*"}, sampling}})
                     == 0;
          success *= ida.addMonitorSink({.sink     = {.stream = csv},
                                         .monitors = {{"steps", "call"}, sampling}})
                     == 0;
          ida.setFixedStep(0.125);
          ida.configureSimulation();
          unsigned callbacks = 0;
          for (double t : {0.0, 0.5})
          {
            ida.initializeSimulation(t);
            ida.runSimulation(t + 0.5, 0.0625, [&](double)
                              { ++callbacks; });
          }
          ida.stopMonitor();
          ida.stopMonitor();

          const auto rows   = nlohmann::json::parse(output.str());
          const auto table  = csv.str();
          success          *= table.starts_with("t,Ida_0_call,Ida_0_steps\n");
          success          *= std::count(table.begin(), table.end(), '\n') == static_cast<std::ptrdiff_t>(rows.size() + 1);
          success          *= callbacks == 16;
          success          *= rows.size() == (sampling == Sampling::ACCEPTED_STEP ? 12u : 20u);

          const auto& first   = rows.at(0).at("Ida_0");
          const auto& ic      = rows.at(1).at("Ida_0");
          const auto& restart = rows.at(rows.size() / 2).at("Ida_0");
          const auto& last    = rows.back().at("Ida_0");

          success *= first.at("call") == 0 && first.at("steps") == 0;
          success *= ic.at("call") == 1 && ic.at("residual_calls") > 0;
          success *= restart.at("call") == 0 && restart.at("steps") == 4;
          success *= last.at("call") == 2 && last.at("steps") == 8;
          success *= last.at("linear_setup_calls") > 0;
          success *= last.at("linear_solve_calls") > 0;
          for (std::size_t i = 1; i < rows.size(); ++i)
          {
            const auto& previous = rows.at(i - 1).at("Ida_0");
            const auto& current  = rows.at(i).at("Ida_0");
            for (const auto* key : {"steps", "residual_evals", "wall_seconds"})
            {
              success *= current.at(key) >= previous.at(key);
            }
          }
        }
        return success.report(__func__);
      }

      TestOutcome solverMonitorFailure()
      {
        TestStatus success = true;
        using Sampling     = AnalysisManager::SolverSelection::Sampling;
        for (auto sampling : {Sampling::OUTPUT, Sampling::ACCEPTED_STEP})
        {
          Model::NullEvaluator<ScalarT, IdxT> model;
          std::ostringstream                  output;
          try
          {
            Ida<ScalarT, IdxT> ida(&model);
            ida.addMonitorSink({.sink     = {.format = Model::VariableMonitorFormat::JSON, .stream = output},
                                .monitors = {{"flag", "steps"}, sampling}});
            ida.setFixedStep(0.125);
            ida.setMaxSteps(1);
            ida.configureSimulation();
            ida.initializeSimulation(0.0, false);
            ida.runSimulation(0.5);
            success *= false;
          }
          catch (const AnalysisManager::Sundials::SundialsException&)
          {
            const auto rows  = nlohmann::json::parse(output.str());
            success         *= rows.size() == (sampling == Sampling::ACCEPTED_STEP ? 3u : 2u);
            success         *= rows.back().at("Ida_0").at("flag") == IDA_TOO_MUCH_WORK;
            success         *= rows.back().at("Ida_0").at("steps") == 1;
          }
        }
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


#pragma once

#include <optional>

#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Errors.hpp>

namespace AnalysisManager
{
  /**
   * @brief The different ways consistent initial conditions can be found.
   *
   * DAE solvers need to have \em consistent initial conditions, which means that all
   * algebraic constraints, when evaluated at the initial conditions, are satisfied
   * (residuals are 0 or near 0). It can happen often that such an initial condition
   * isn't exactly known - for instance if a dicontinuity is inserted into the solution
   * or if a simulation wants to start at steady state (whatever that is).
   *
   * @sa DynamicSolver::initializeSimulation()
   */
  enum class ConsistentICType
  {
    /**
     * @brief Initialize the state of the system \f(y\f) based on the given derivatives \f(\dot{y}\f).
     *
     * Finds values of the state that have the given derivatives. This is commonly used to initialize
     * the simulation at steady state, by setting all of the derivatives to 0.
     */
    Y,
    /**
     * @brief Initialize the algebraic state of the system \f(z\f) and the derivatives of the
     * differential state \f(\dot{x}\f) given the values of the differential state \f(x\f).
     *
     * Finds the values of the algebraic components that satisfy the constraint at the current idfferential
     * state of the system. This is commonly used to re-initialize the system after a discontinuity is
     * inserted. The algebraics will become discontinuous to adapt to the discontinuity, but the differentials
     * will stay in place.
     *
     * @note To use this mode, the system being simulated \em must have properly tagged differential variables
     * using \ref GridKit::Model::Evaluator::tagDifferentiable() and \ref GridKit::Model::Evaluator::tag().
     */
    YA_YDP
  };

  template <class ScalarT, typename IdxT>
  class DynamicSolver
  {
    using RealT = typename GridKit::ScalarTraits<ScalarT>::RealT;

    using StepCallback = std::function<void(RealT)>;

  public:
    DynamicSolver(GridKit::Model::Evaluator<ScalarT, IdxT>* model)
      : model_(model)
    {
    }

    virtual ~DynamicSolver()
    {
    }

    GridKit::Model::Evaluator<ScalarT, IdxT>* getModel()
    {
      return model_;
    }

    /**
     * @brief Sets the tolerance to be used for the simulation.
     *
     * These tolerances will only be used if the step controller mode is set to adaptive step. \see setFixedStep()
     *
     * A default relative tolerance will be selected if the simulation is configured before this function is called.
     *
     * @note The changes from this function may not take effect until \ref configureSimulation() is called.
     *
     * @param rel_tol The relative tolerance - the percentage by which the numerical solution is allowed to differ from
     *                the true solution. Must be positive. The is more of a guideline than a strict rule - integrators
     *                will attempt to estimate the amount of error made to keep it under this percentage, but it is not
     *                exact. For this reason, integrators may choose to undershoot this requirement by a certain fudge
     *                factor to keep the unknown true error under the relative tolerance.
     * @param abs_tol_override An optional override for the absolute tolerance. The absolute tolerance is an additional
     *                         flat amount the numerical solution is allowed to differ from the true solution - typically
     *                         given in addition to the more valuable relative tolerance to prevent numerical instability
     *                         from parts of the solution close to 0. For this reason, absolute tolerance is typically
     *                         chosen per-component, and is informed by the model. By default, integrators should query
     *                         the model with the given relative tolerance (`rel_tol`) to obtain this absolute tolerance.
     *                         If `abs_tol_override > 0`, this default behavior is overridden and instead the absolute tolerance
     *                         for every component is set to the value of `abs_tol_override`.
     */
    virtual void setTolerance(RealT rel_tol, RealT abs_tol_override = 0)
    {
      rel_tol_          = rel_tol;
      abs_tol_override_ = abs_tol_override;
    }

    /**
     * @brief Sets the maximum number of steps the next call to \ref runSimulation() can take before stopping.
     *
     * Sometimes, certain parts of a simulation can become very difficult for the integrator to solve, which will drop its
     * step size to be very small. The amount of computation can become unbounded, causing the simulation to look like
     * it's frozen. Setting the max steps can avoid this - once the maximum number of steps is reached, the simulation will
     * quit with a partially finished state.
     *
     * @todo Document what users should do to detect a partially finished state and what they should do after
     *
     * @todo It doesn't make sense that `max_steps` is of type `IdxT` - this has nothing to do with the linear algebra and should
     *       be independent of that.
     *
     * @todo Note that IDA technically uses a 3-way flag for this: negative to disable, 0 for default
     *       behavior, and positive to override. Document what kinds of flags there are and the restrictions on `max_steps`.
     *
     * @param max_steps The maximum number of steps.
     */
    virtual void setMaxSteps(IdxT max_steps)
    {
      max_steps_ = max_steps;
    }

    /**
     * @brief Sets which step controller mode is used, and the step size of the fixed step controller.
     *
     * The available step controller modes are:
     * - Adaptive step (`fixed_time_step == 0`) - the step size will be selected automatically based on tolerance. \see setTolerance()
     * - Fixed step (`fixed_time_step > 0`) - the step size will be static, set to the value of `fixed_time_step`.
     *
     * @note The changes from this function may not take effect until \ref configureSimulation() is called.
     *
     * @param fixed_time_step A combination of boolean flag that sets the step controller mode and the step size for fixed step mode (see above).
     *                        Must be non-negative.
     */
    virtual void setFixedStep(RealT fixed_time_step)
    {
      fixed_time_step_ = fixed_time_step;
    }

    /**
     * @brief Sets the preferred order to be used by the integrator.
     *
     * Different integrators will support different sets of orders. Consult the documentation on a particular
     * integrator to find the list of supported orders for that integrator, as well as the default order.
     *
     * The integrator will try to perform a majority of the simulation at this order, but in some edge cases
     * may choose to perform integration at a different order instead.
     *
     * Integrators should make a reasonable choice for default order that will provide good efficiency for medium-large
     * problems. The default order may not be the \em best choice for \em all problems, but it should be <em>one of the best</em>
     * choices for <em>most</em> problems.
     *
     * @note The changes from this function may not take effect until \ref configureSimulation() is called.
     *
     * @throws std::invalid_argument Thrown if `order` is not supported by the integrator.
     */
    virtual void setPreferredOrder(unsigned order) = 0;

    /**
     * @brief Sets how consistent initial conditions should be found in \ref initializeSimulation().
     *
     * @sa ConsistentICType
     *
     * @param consistent_ic_type The mode that should be used when finding consistent initial conditions.
     */
    virtual void setConsistentICType(ConsistentICType consistent_ic_type)
    {
      consistent_ic_type_ = consistent_ic_type;
    }

    /**
     * @brief Allocate necessary memory for integrator and all sub-systems. Applies configured options.
     *
     * @note Since this allocates the necessary memory for internal integrator buffers and e.g. linear algebra buffers,
     * this function needs to be called any time the sizes of model objects, such as residual or Jacobian, change.
     *
     * @pre Needs to know the size of model objects, such as residual and Jacobian. For this reason, \ref GridKit::Model::Evaluator::allocate()
     *      must be called on \ref model_, and \ref GridKit::Model::Evaluator::size() and \ref GridKit::Model::Evaluator::nnz() must return
     *      corect values for the size of the residual and Jacobian, respectively.
     *
     * @returns An error code, or 0 if successful. Error codes are undefined, and cannot be recovered from, in general. If an error is encountered,
     *          details on the error should be logged. Some errors may throw instead of returning.
     */
    virtual int configureSimulation() = 0;

    /**
     * @brief Set the current time of the simulation, optionally find consistent initial conditions based on the current values of
     *        [`model_->y()`](\ref GridKit::Model::Evaluator::y()) and [`model_->yp()`](\ref GridKit::Model::Evaluator::yp()), and
     *        notify the integrator that it needs to discard all previous internal memory about the simulation, as if the simulation
     *        should be started anew.
     *
     * If the model is [configured to be monitored](\ref GridKit::Model::Evaluator::monitoring()), the model will be updated
     * with the new consistent initial condition, and monitored variables will be triggered to be printed using
     * [`printMonitoredVariables()`](\ref GridKit::Model::Evaluator::printMonitoredVariables()).
     *
     * @note This function must be called if a discontinuity is introduced in the model. In such a case, you must integrate up to the
     *       discontinuity, stop the simulation, introduce the discontinuity, then re-call this function, allowing for new consistent
     *       initial conditions to be found after the discontinuity. It's typically recommended to use the \ref ConsistentICType::YA_YDP
     *       mode in this scenario.
     *
     * @pre Must have already called \ref configureSimulation()
     *
     * @returns An error code, or 0 if successful. Error codes are undefined, and cannot be recovered from, in general. If an error is encountered,
     *          details on the error should be logged. Some errors may throw instead of returning.
     */
    virtual int initializeSimulation(RealT t0, bool findConsistent = true) = 0;

    /**
     * @brief Perform the simulation.
     *
     * Reports output at regular intervals based on `dt_monitor` if \ref model_ [is configured to be monitored](\ref GridKit::Model::Evaluator::monitoring())
     * by using [`printMonitoredVariables()`](\ref GridKit::Model::Evaluator::printMonitoredVariables()).
     *
     * @todo Remove `step_callback` and transition all remaining examples to use monitoring system instead.
     *
     * @param tf The final time of the simulation. Simulation is ran until this time is reached. If the simulation is successful,
     *           then the internal simulation time of the integrator is set to at least `tf`, but it may go beyond this time.
     *           Must be greater than the current internal simulation time of the integrator (see \ref initializeSimulation())
     *
     * @param dt_monitor The period at which the output is reported. If `dt_monitor == 0`, then the period is set to the interval of simulation,
     *                   meaning output is reported only at `tf`.
     *
     * @param step_callback If provided, this function will be called every time output is reported with the current simulation time as an argument.
     *
     * @returns An error code, or 0 if successful. Error codes are undefined, and cannot be recovered from, in general. If an error is encountered,
     *          details on the error should be logged. Some errors may throw instead of returning.
     */
    virtual int runSimulation(RealT tf, RealT dt_monitor = 0, std::optional<StepCallback> step_callback = {}) = 0;

  protected:
    GridKit::Model::Evaluator<ScalarT, IdxT>* model_;
    ConsistentICType                          consistent_ic_type_{ConsistentICType::YA_YDP};

    /**
     * @todo It doesn't make sense that this is of type `IdxT` - this has nothing to do with the linear algebra and should
     *       be independent of that.
     *
     * @sa setMaxSteps()
     */
    IdxT max_steps_{};

    /// @sa setFixedStep()
    RealT fixed_time_step_{};

    /**
     * @brief Default relative tolerance if the user does not provide one.
     *
     * @sa setTolerance() rel_tol_
     */
    static constexpr ScalarT DEFAULT_REL_TOL = 1e-5;

    /// @sa setTolerance()
    RealT rel_tol_{DEFAULT_REL_TOL};
    /// @sa setTolerance()
    RealT abs_tol_override_{};
  };

} // namespace AnalysisManager

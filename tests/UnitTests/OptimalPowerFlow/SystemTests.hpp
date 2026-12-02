#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

#include "CoupledComponent.hpp"
#include "SystemTestData.hpp"
#include "TestHelpers.hpp"

namespace GridKit
{
  namespace Testing
  {
    namespace OPF = GridKit::OptimalPowerFlow;

    /**
     * @brief System assembly and derivatives on a three-bus
     * network
     *
     * A round-rotor machine at buses 1 and 3 supplies the load at bus 2.
     */
    class SystemTests
    {
      using RealT         = double;
      using IdxT          = size_t;
      using VariableT     = DependencyTracking::Variable;
      using DependencyMap = VariableT::DependencyMap;
      using SystemT       = OPF::SystemModel<RealT, IdxT>;
      using TrackedT      = OPF::SystemModel<VariableT, IdxT>;

    public:
      // The Jacobian entries reach 13.4 eps against dependency tracking.
      static constexpr RealT kTol =
          static_cast<RealT>(32.0) * std::numeric_limits<RealT>::epsilon();

      /// Balance equalities and magnitude inequalities at every bus, within the limits that the system is given
      TestOutcome allocation()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        system.setVoltageLimits(SystemTestData::VMIN, SystemTestData::VMAX);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        success *= system.size() == SystemTestData::NUM_VARIABLES;
        success *= system.sizeConstraints() == SystemTestData::NUM_CONSTRAINTS;

        const auto&  tag     = system.tag();
        const RealT* g_lower = system.gLower().getData();
        const RealT* g_upper = system.gUpper().getData();
        for (const IdxT i : SystemTestData::BALANCE_ROWS)
        {
          success *= !tag[i] && isEqual(g_lower[i], ZERO<RealT>) && isEqual(g_upper[i], ZERO<RealT>);
        }
        for (const IdxT i : SystemTestData::MAGNITUDE_ROWS)
        {
          success *= tag[i] && isEqual(g_lower[i], SystemTestData::VMIN * SystemTestData::VMIN) && isEqual(g_upper[i], SystemTestData::VMAX * SystemTestData::VMAX);
        }

        // The imaginary voltage of the first bus, the reference, is fixed at zero
        success *= isEqual(system.xLower().getData()[1], ZERO<RealT>) && isEqual(system.xUpper().getData()[1], ZERO<RealT>);

        return success.report(__func__);
      }

      /// Enzyme system Jacobian equals the dependency-tracking Jacobian
      TestOutcome jacobian()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, SystemTestData::POINT);
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const auto enzyme = MapFromCsr(system.getCsrJacobian());

        TrackedT tracked(SystemTestData::data());
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= tracked.getCsrJacobian() != nullptr;
        setVariables(tracked, SystemTestData::POINT);
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const auto dependencies = MapFromCsr(tracked.getCsrJacobian());

        success *= enzyme.size() == dependencies.size();
        if (!success)
        {
          return success.report(__func__);
        }
        for (IdxT i = 0; i < enzyme.size(); ++i)
        {
          success *= isEqual(enzyme[i], dependencies[i], kTol);
        }

        return success.report(__func__);
      }

      /// Enzyme objective gradient equals the dependency-tracking gradient
      TestOutcome gradient()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, SystemTestData::POINT);
        success *= system.evaluateGradient() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        TrackedT tracked(SystemTestData::data());
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(tracked, SystemTestData::POINT);
        success *= tracked.evaluateGradient() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* enzyme       = system.gradient().getData();
        const RealT* dependencies = tracked.gradient().getData();
        for (IdxT j = 0; j < system.size(); ++j)
        {
          success *= isEqual(enzyme[j], dependencies[j], kTol);
        }

        return success.report(__func__);
      }

      /// The Hessian keeps its pattern and is linear in the factors
      TestOutcome hessianLinearity()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, SystemTestData::POINT);

        const auto               expected_pattern = pattern(*system.getCsrHessian());
        const IdxT               nnz              = system.getCsrHessian()->getNnz();
        const std::vector<RealT> zeros(system.sizeConstraints(), ZERO<RealT>);
        std::vector<RealT>       lambda(system.sizeConstraints());
        for (IdxT i = 0; i < lambda.size(); ++i)
        {
          lambda[i] = LAMBDA_SCALE * static_cast<RealT>(i + 1);
        }

        const std::vector<RealT> objective    = hessianValues(system, SIGMA, zeros);
        success                              *= pattern(*system.getCsrHessian()) == expected_pattern;
        const std::vector<RealT> constraints  = hessianValues(system, ZERO<RealT>, lambda);
        success                              *= pattern(*system.getCsrHessian()) == expected_pattern;
        const std::vector<RealT> lagrangian   = hessianValues(system, SIGMA, lambda);
        success                              *= pattern(*system.getCsrHessian()) == expected_pattern;

        success *= system.getCsrHessian()->getNnz() == nnz;
        success *= objective.size() == nnz && constraints.size() == nnz && lagrangian.size() == nnz;
        if (!success)
        {
          return success.report(__func__);
        }
        for (IdxT k = 0; k < nnz; ++k)
        {
          success *= isEqual(lagrangian[k], objective[k] + constraints[k], kTol);
        }

        return success.report(__func__);
      }

      /// Every bus starts flat without a phase shift, and at its no-load angle with one: a shift of 0.4 on
      /// branch 1-2 of the ring with reactances 0.1, 0.1, and 0.2 puts bus 2 at -0.3 and bus 3 at -0.2
      TestOutcome startAngles()
      {
        TestStatus success = true;

        SystemT flat(SystemTestData::data());
        success *= flat.allocate() == 0 && flat.initialize() == 0;

        auto data                                                     = SystemTestData::data();
        data.branch[0].initial_values[PD::BranchInitialValues::phase] = PHASE_SHIFT;

        SystemT shifted(data);
        success *= shifted.allocate() == 0 && shifted.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        const RealT* x = shifted.x().getData();
        for (IdxT k = 0; k < NO_LOAD_ANGLES.size(); ++k)
        {
          success *= isEqual(flat.x().getData()[2 * k], ONE<RealT>) && isEqual(flat.x().getData()[2 * k + 1], ZERO<RealT>);
          success *= isEqual(x[2 * k], std::cos(NO_LOAD_ANGLES[k]), kTol) && isEqual(x[2 * k + 1], std::sin(NO_LOAD_ANGLES[k]), kTol);
        }

        return success.report(__func__);
      }

      /// Without limits the magnitude inequalities keep their constraints, with infinite bounds
      TestOutcome unboundedInequalities()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= system.sizeConstraints() == SystemTestData::NUM_CONSTRAINTS;

        const auto&  tag     = system.tag();
        const RealT* g_lower = system.gLower().getData();
        const RealT* g_upper = system.gUpper().getData();
        for (const IdxT i : SystemTestData::MAGNITUDE_ROWS)
        {
          success *= tag[i] && std::isinf(g_lower[i]) && std::isinf(g_upper[i]);
        }
        success *= system.evaluateConstraints() == 0;
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= system.getCsrJacobian()->getNumRows() == system.sizeConstraints();

        TrackedT tracked(SystemTestData::data());
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= tracked.getCsrJacobian()->getNumRows() == tracked.sizeConstraints();

        return success.report(__func__);
      }

      /// Invalid bus numbers and connections, and classes with no steady-state model, are rejected
      TestOutcome configuration()
      {
        using BusType = PD::BusData<RealT, IdxT>::BusType;

        TestStatus success = true;

        auto repeated          = SystemTestData::data();
        repeated.bus[1].bus_id = 1;

        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(repeated); });

        auto missing = SystemTestData::data();
        missing.genrou[0].buses.clear();
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(missing); });

        auto duplicate                             = SystemTestData::data();
        duplicate.branch[1].disambiguation_string  = duplicate.branch[0].disambiguation_string;
        success                                   *= configurationRejected([&]()
                                         { return SystemT(duplicate).verify(); });

        auto unknown                                     = SystemTestData::data();
        unknown.loadzip[0].buses[PD::LoadZIPBuses::bus]  = 99;
        success                                         *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(unknown); });

        auto infinite             = SystemTestData::data();
        infinite.bus[0].bus_type  = BusType::SLACK;
        success                  *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(infinite); });

        auto source = SystemTestData::data();
        source.constant_source.emplace_back();
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(source); });

        return success.report(__func__);
      }

      /// A signal has one device that gives it, and a port that names it reads that device
      TestOutcome signals()
      {
        TestStatus success = true;

        success *= SystemT(SystemTestData::controllerData()).verify().passed();

        auto unknown                                                            = SystemTestData::controllerData();
        unknown.gov[0].signal_outputs[PD::Governor::Tgov1SignalOutputs::pmech]  = 99;
        success                                                                *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(unknown); });

        auto missing = SystemTestData::controllerData();
        missing.exciter[0].signal_outputs.clear();
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(missing); });

        auto repeated                                                    = SystemTestData::controllerData();
        repeated.genrou[1].signal_inputs[PD::GenrouSignalInputs::pmech]  = repeated.genrou[0].signal_inputs.at(PD::GenrouSignalInputs::pmech);
        success                                                         *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(repeated); });

        // An electrical control reads its converter and gives its Volt/VAr reference to the plant control
        success *= SystemT(SystemTestData::plantData()).verify().passed();

        auto unread = SystemTestData::plantData();
        unread.reecb[0].signal_inputs.erase(PD::Controller::ReecbSignalInputs::qgen);
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(unread); });

        auto ungiven = SystemTestData::plantData();
        ungiven.reecb[0].signal_inputs.erase(PD::Controller::ReecbSignalInputs::qext);
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(ungiven); });

        ungiven.repca.clear();
        success *= SystemT(ungiven).verify().passed();

        return success.report(__func__);
      }

      TestOutcome connections()
      {
        TestStatus success        = true;
        auto       owner_ptr      = std::make_unique<EqualityOwner>();
        auto       component_ptr  = std::make_unique<CoupledComponent>();
        auto&      owner          = *owner_ptr;
        auto&      component      = *component_ptr;
        success                  *= component.connect(0, owner, {1, 1}) == 0;
        success                  *= component.connect(1, owner) == 0;
        success                  *= component.connect(2, owner) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success     *= component.connect(3, owner) != 0;
        success     *= component.connect(0, owner, {2, 0}) != 0;
        success     *= component.connect(0, owner, {0, 2}) != 0;
        success     *= component.connect(0, owner, {INVALID_INDEX<IdxT>, 0}) != 0;
        success     *= component.ports()[0].offset.variables == 1;
        success     *= component.ports()[0].offset.constraints == 1;
        auto system  = makeSystem<RealT>(std::move(owner_ptr), std::move(component_ptr));
        success     *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= component.connect(1, owner, {1, 0}) != 0;
        return success.report(__func__);
      }

      TestOutcome objectiveAssembly()
      {
        TestStatus success  = true;
        auto       system   = coupledSystem();
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, COUPLED_X);
        success *= system.evaluateObjective() == 0;
        success *= system.evaluateGradient() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success               *= isEqual(system.f(), 18.5);
        const RealT* gradient  = system.gradient().getData();
        success               *= isEqual(gradient[0], 3.0);
        success               *= isEqual(gradient[1], 2.0);
        success               *= isEqual(gradient[2], 5.0);
        return success.report(__func__);
      }

      /// Contributions add to the constraint they belong to, and only the
      /// tagged inequality starts unbounded
      TestOutcome constraintAssembly()
      {
        TestStatus success  = true;
        auto       system   = coupledSystem();
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= system.tag() == std::vector<bool>{false, false, false, true};
        for (IdxT i = 0; i < 3; ++i)
        {
          success *= isEqual(system.gLower().getData()[i], ZERO<RealT>) && isEqual(system.gUpper().getData()[i], ZERO<RealT>);
        }
        success *= std::isinf(system.gLower().getData()[3]) && std::isinf(system.gUpper().getData()[3]);

        setVariables(system, COUPLED_X);
        success *= system.evaluateConstraints() == 0;
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* g     = system.g().getData();
        success           *= isEqual(g[0], 20.0);
        success           *= isEqual(g[1], -4.0);
        success           *= isEqual(g[2], 15.0);
        success           *= isEqual(g[3], 31.0);
        const auto actual  = MapFromCsr(system.getCsrJacobian());
        success           *= isEqual(actual.at(0), DependencyMap{{0, 5.0}, {2, 2.0}}, kTol);
        success           *= isEqual(actual.at(1), DependencyMap{{0, 3.0}, {1, 2.0}}, kTol);
        success           *= isEqual(actual.at(2), DependencyMap{{1, 5.0}, {2, 3.0}}, kTol);
        success           *= isEqual(actual.at(3), DependencyMap{{0, 3.0}, {1, 2.0}, {2, 10.0}}, kTol);
        return success.report(__func__);
      }

      TestOutcome hessianAssembly()
      {
        TestStatus success  = true;
        auto       system   = coupledSystem();
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, COUPLED_X);
        setMultipliers(system, COUPLED_LAMBDA);
        success *= system.evaluateHessian(2.0) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const auto actual  = MapFromCsr(system.getCsrHessian());
        success           *= actual.at(0).empty();
        success           *= isEqual(actual.at(1), DependencyMap{{0, 18.0}}, kTol);
        success           *= isEqual(actual.at(2), DependencyMap{{0, 3.0}, {1, 7.0}, {2, 24.0}}, kTol);
        return success.report(__func__);
      }

      TestOutcome repeatedVariables()
      {
        TestStatus success  = true;
        auto       system   = coupledSystem(true);
        success            *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        setVariables(system, COUPLED_X);
        setMultipliers(system, COUPLED_LAMBDA);
        success *= system.evaluateGradient() == 0;
        success *= system.evaluateHessian(2.0) == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        const RealT* gradient  = system.gradient().getData();
        success               *= isEqual(gradient[0], 0.0);
        success               *= isEqual(gradient[1], 6.0);
        success               *= isEqual(gradient[2], 5.0);
        const auto actual      = MapFromCsr(system.getCsrHessian());
        success               *= actual.at(0).empty();
        success               *= isEqual(actual.at(1), DependencyMap{{1, 36.0}}, kTol);
        success               *= isEqual(actual.at(2), DependencyMap{{1, 10.0}, {2, 24.0}}, kTol);
        return success.report(__func__);
      }

      TestOutcome connectionOwnership()
      {
        TestStatus    success = true;
        EqualityOwner owner;
        auto          component = std::make_unique<CoupledComponent>();
        for (IdxT port = 0; port < CoupledComponent::NUM_PORT_VARIABLES.size(); ++port)
        {
          success *= component->connect(port, owner) == 0;
          if (!success)
          {
            return success.report(__func__);
          }
        }
        auto system  = makeSystem<RealT>(std::move(component));
        success     *= !system.verify().passed();
        success     *= system.allocate() != 0;
        return success.report(__func__);
      }

    private:
      static constexpr std::array<RealT, 3> COUPLED_X{2.0, 3.0, 5.0};
      static constexpr std::array<RealT, 4> COUPLED_LAMBDA{3.0, 5.0, 7.0, 11.0};

      static SystemT coupledSystem(bool repeated = false)
      {
        auto owner           = std::make_unique<EqualityOwner>();
        auto component       = std::make_unique<CoupledComponent>();
        IdxT variable_offset = 0;
        if (repeated)
        {
          variable_offset = 1;
        }
        if (component->connect(0, *owner, {1, 1}) != 0
            || component->connect(1, *owner, {variable_offset, 0}) != 0
            || component->connect(2, *owner) != 0)
        {
          throw std::invalid_argument("Invalid component test connections");
        }
        return makeSystem<RealT>(std::move(owner), std::move(component));
      }

      static constexpr RealT                PHASE_SHIFT = 0.4;
      static constexpr std::array<RealT, 3> NO_LOAD_ANGLES{0.0, -0.3, -0.2};

      static constexpr RealT SIGMA        = 0.7;
      static constexpr RealT LAMBDA_SCALE = 0.25;

      /// Hessian values at `sigma` and `lambda`, or none if the evaluation fails
      static std::vector<RealT> hessianValues(SystemT& system, RealT sigma, const std::vector<RealT>& lambda)
      {
        setMultipliers(system, lambda);
        if (system.evaluateHessian(sigma) != 0)
        {
          return {};
        }
        auto* hessian = system.getCsrHessian();
        return std::vector<RealT>(hessian->getValues(), hessian->getValues() + hessian->getNnz());
      }
    };
  } // namespace Testing
} // namespace GridKit

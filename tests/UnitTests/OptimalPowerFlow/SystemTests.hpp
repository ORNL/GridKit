#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModel.hpp>
#include <GridKit/Model/OptimalPowerFlow/SystemModelData.hpp>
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
     * Generator 1 is cheaper, but the rating of branch 1-2 forces generator
     * 3 to cover part of the load at bus 2.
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

      /// Balance equalities and magnitude inequalities at every bus, and flow
      /// inequalities at every branch, unlimited at the unrated ones
      TestOutcome allocation()
      {
        TestStatus success = true;

        SystemT system(SystemTestData::data());
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }

        // Three buses and two generators with two variables each
        success *= system.size() == 10;
        success *= system.sizeConstraints() == SystemTestData::BALANCE_ROWS.size() + SystemTestData::MAGNITUDE_ROWS.size() + SystemTestData::FLOW_ROWS.size() + SystemTestData::UNRATED_ROWS.size();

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
        for (const IdxT i : SystemTestData::FLOW_ROWS)
        {
          success *= tag[i] && std::isinf(g_lower[i]) && isEqual(g_upper[i], SystemTestData::SMAX * SystemTestData::SMAX);
        }
        for (const IdxT i : SystemTestData::UNRATED_ROWS)
        {
          success *= tag[i] && std::isinf(g_lower[i]) && std::isinf(g_upper[i]);
        }

        // The imaginary voltage of reference bus 1 is fixed at zero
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

      /// Inequalities without limits keep their constraints, with infinite
      /// bounds
      TestOutcome unboundedInequalities()
      {
        TestStatus success = true;

        auto unbounded = SystemTestData::data();
        for (auto& bus : unbounded.bus)
        {
          bus.parameters.erase(OPF::BusParameters::Vmin);
          bus.parameters.erase(OPF::BusParameters::Vmax);
        }
        for (auto& branch : unbounded.branch)
        {
          branch.parameters.erase(OPF::BranchParameters::Smax);
        }

        SystemT system(unbounded);
        success *= system.allocate() == 0 && system.initialize() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= system.sizeConstraints() == SystemTestData::BALANCE_ROWS.size() + SystemTestData::MAGNITUDE_ROWS.size() + SystemTestData::FLOW_ROWS.size() + SystemTestData::UNRATED_ROWS.size();

        const auto&  tag     = system.tag();
        const RealT* g_lower = system.gLower().getData();
        const RealT* g_upper = system.gUpper().getData();
        for (IdxT i = 0; i < system.sizeConstraints(); ++i)
        {
          success *= !tag[i] || (std::isinf(g_lower[i]) && std::isinf(g_upper[i]));
        }
        success *= system.evaluateConstraints() == 0;
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= system.getCsrJacobian()->getNumRows() == system.sizeConstraints();

        TrackedT tracked(unbounded);
        success *= tracked.allocate() == 0 && tracked.initialize() == 0;
        success *= tracked.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        success *= tracked.getCsrJacobian()->getNumRows() == tracked.sizeConstraints();

        return success.report(__func__);
      }

      /// Invalid bus numbers and connections are rejected
      TestOutcome configuration()
      {
        TestStatus success = true;

        auto repeated          = SystemTestData::data();
        repeated.bus[1].number = 1;

        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(repeated); });

        auto invalid           = SystemTestData::data();
        invalid.bus[0].number  = INVALID_INDEX<IdxT>;
        success               *= configurationRejected([&]()
                                         { return SystemT(invalid).verify(); });

        auto missing = SystemTestData::data();
        missing.generator[0].buses.clear();
        success *= configurationRejected([&]()
                                         { return SystemT(missing).verify(); });

        auto duplicate          = SystemTestData::data();
        duplicate.branch[1].id  = duplicate.branch[0].id;
        success                *= configurationRejected([&]()
                                         { return SystemT(duplicate).verify(); });

        auto unknown                                = SystemTestData::data();
        unknown.load[0].buses[OPF::LoadBuses::bus]  = 99;
        success                                    *= configurationRejected([&]()
                                         { return SystemT(unknown).verify(); });

        return success.report(__func__);
      }

      /// Buses and devices from a JSON input file
      TestOutcome parseCase()
      {
        TestStatus success = true;

        const auto data = parse(jsonCase());

        success *= isEqual(data.va_base, 100.0e6);
        success *= data.bus.size() == 2 && std::get<bool>(data.bus[0].parameters.at(OPF::BusParameters::reference));
        success *= !data.bus[1].parameters.contains(OPF::BusParameters::reference);
        success *= isEqual(std::get<RealT>(data.bus[1].parameters.at(OPF::BusParameters::Vmin)), 0.95);
        success *= isEqual(std::get<RealT>(data.bus[1].parameters.at(OPF::BusParameters::B)), 0.1);

        success *= data.branch.size() == 1 && data.branch[0].buses.at(OPF::BranchBuses::bus2) == 2;
        success *= isEqual(std::get<RealT>(data.branch[0].parameters.at(OPF::BranchParameters::Smax)), 0.6);
        success *= !data.branch[0].parameters.contains(OPF::BranchParameters::tap);

        success *= data.generator.size() == 1 && !std::get<bool>(data.generator[0].parameters.at(OPF::GeneratorParameters::in_service));
        success *= data.load.size() == 1;

        // An unknown device class, parameter, and port
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Transformer", "id": "t", "ports": {}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"Pd": 1.0}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"node": 2}, "params": {}})"));

        // A boolean real and a numeric service status are read, and rejected by the model
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(parse(jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"P": true}})"))); });
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(parse(jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"in_service": 1}})"))); });

        return success.report(__func__);
      }

      /// A component has one bus port and one signal input, and connects before allocation
      TestOutcome connections()
      {
        TestStatus success = true;

        auto  bus_owner        = std::make_unique<OPF::Bus<RealT, IdxT>>(OPF::BusData<RealT, IdxT>{});
        auto  component_owner  = std::make_unique<CoupledComponent>();
        auto& bus              = *bus_owner;
        auto& component        = *component_owner;
        success               *= component.connect(0, bus) == 0;
        success               *= component.connect(1, bus) != 0;
        success               *= component.connect(0, SignalT::variable(1)) == 0;
        success               *= component.connect(1, SignalT::variable(1)) != 0;
        success               *= component.connect(0, SignalT::variable(0, 2)) != 0;

        auto system  = makeSystem<RealT>(std::move(bus_owner), std::move(component_owner));
        success     *= system.allocate() == 0;
        success     *= component.connect(0, bus) != 0;
        success     *= component.connect(0, SignalT::variable(1)) != 0;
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
        success               *= isEqual(gradient[0], 3.0) && isEqual(gradient[1], 0.0);
        success               *= isEqual(gradient[2], 2.0) && isEqual(gradient[3], 0.0);
        success               *= isEqual(gradient[4], 5.0);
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
        success *= system.tag() == std::vector<bool>{false, false, true, false, false, true, false, true};
        for (const IdxT i : std::array<IdxT, 5>{0, 1, 3, 4, 6})
        {
          success *= isEqual(system.gLower().getData()[i], ZERO<RealT>) && isEqual(system.gUpper().getData()[i], ZERO<RealT>);
        }
        success *= std::isinf(system.gLower().getData()[7]) && std::isinf(system.gUpper().getData()[7]);

        setVariables(system, COUPLED_X);
        success *= system.evaluateConstraints() == 0;
        success *= system.evaluateJacobian() == 0;
        if (!success)
        {
          return success.report(__func__);
        }
        constexpr std::array<RealT, 8> G{16.0, 5.0, 5.0, 0.0, 0.0, 10.0, 10.0, 31.0};
        for (IdxT i = 0; i < G.size(); ++i)
        {
          success *= isEqual(system.g().getData()[i], G[i]);
        }
        const auto actual  = MapFromCsr(system.getCsrJacobian());
        success           *= isEqual(actual.at(0), DependencyMap{{0, 11.0}, {1, 4.0}, {2, 2.0}}, kTol);
        success           *= isEqual(actual.at(1), DependencyMap{{0, -8.0}, {1, -4.0}, {2, 5.0}, {4, 3.0}}, kTol);
        success           *= isEqual(actual.at(6), DependencyMap{{0, 5.0}, {4, 2.0}}, kTol);
        success           *= isEqual(actual.at(7), DependencyMap{{0, 3.0}, {2, 2.0}, {4, 10.0}}, kTol);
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
        success           *= isEqual(actual.at(0), DependencyMap{{0, -6.0}}, kTol);
        success           *= isEqual(actual.at(1), DependencyMap{{1, -6.0}}, kTol);
        success           *= isEqual(actual.at(2), DependencyMap{{0, 16.0}, {2, 2.0}}, kTol);
        success           *= isEqual(actual.at(3), DependencyMap{{3, 2.0}}, kTol);
        success           *= isEqual(actual.at(4), DependencyMap{{0, 7.0}, {2, 5.0}, {4, 24.0}}, kTol);
        return success.report(__func__);
      }

      /// The signal is the bus voltage that the component also reads at its bus port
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
        success               *= isEqual(gradient[0], 4.0) && isEqual(gradient[1], 0.0);
        success               *= isEqual(gradient[2], 0.0) && isEqual(gradient[3], 0.0);
        success               *= isEqual(gradient[4], 5.0);
        const auto actual      = MapFromCsr(system.getCsrHessian());
        success               *= isEqual(actual.at(0), DependencyMap{{0, 26.0}}, kTol);
        success               *= isEqual(actual.at(2), DependencyMap{{2, 2.0}}, kTol);
        success               *= isEqual(actual.at(4), DependencyMap{{0, 12.0}, {4, 24.0}}, kTol);
        return success.report(__func__);
      }

      /// The bus and the signal must belong to the system
      TestOutcome connectionOwnership()
      {
        TestStatus success = true;

        const OPF::Bus<RealT, IdxT> other(OPF::BusData<RealT, IdxT>{});

        const auto verified = [&](bool own_bus, const SignalT& signal)
        {
          auto bus       = std::make_unique<OPF::Bus<RealT, IdxT>>(OPF::BusData<RealT, IdxT>{});
          auto component = std::make_unique<CoupledComponent>();
          component->connect(0, other);
          if (own_bus)
          {
            component->connect(0, *bus);
          }
          component->connect(0, signal);
          return makeSystem<RealT>(std::move(bus), std::move(component)).verify().passed();
        };

        // Two bus variables and one of the component
        success *= verified(true, SignalT::variable(2));
        success *= !verified(false, SignalT::variable(2));
        success *= !verified(true, SignalT::variable(3));
        success *= !verified(true, SignalT::input(0));

        auto unconnected  = makeSystem<RealT>(std::make_unique<CoupledComponent>());
        success          *= !unconnected.verify().passed();
        success          *= unconnected.allocate() != 0;
        return success.report(__func__);
      }

    private:
      // Bus 1 Vr, Vi. Bus 2 Vr, Vi. Component X.
      static constexpr std::array<RealT, 5> COUPLED_X{2.0, 1.0, 3.0, 1.0, 5.0};

      // Bus 1 P, Q, VM2. Bus 2 P, Q, VM2. Component C, D.
      static constexpr std::array<RealT, 8> COUPLED_LAMBDA{3.0, 5.0, 1.0, 1.0, 1.0, 1.0, 7.0, 11.0};

      /// Component at bus 1, a shunt, that reads the real voltage of bus 2, or of bus 1 if `repeated`
      static SystemT coupledSystem(bool repeated = false)
      {
        OPF::BusData<RealT, IdxT> shunt;
        shunt.number                            = 1;
        shunt.parameters[OPF::BusParameters::G] = -2.0;
        shunt.parameters[OPF::BusParameters::B] = -2.0;

        OPF::BusData<RealT, IdxT> remote;
        remote.number = 2;

        auto bus1      = std::make_unique<OPF::Bus<RealT, IdxT>>(shunt);
        auto bus2      = std::make_unique<OPF::Bus<RealT, IdxT>>(remote);
        auto component = std::make_unique<CoupledComponent>();
        IdxT variable  = 2;
        if (repeated)
        {
          variable = 0;
        }
        if (component->connect(0, *bus1) != 0
            || component->connect(0, SignalT::variable(variable)) != 0)
        {
          throw std::invalid_argument("Invalid component test connections");
        }
        return makeSystem<RealT>(std::move(bus1), std::move(bus2), std::move(component));
      }

      static constexpr RealT SIGMA        = 0.7;
      static constexpr RealT LAMBDA_SCALE = 0.25;

      static OPF::SystemModelData<RealT, IdxT> parse(const std::string& text)
      {
        std::istringstream input(text);
        return OPF::parseSystemModelData(input);
      }

      /// Two-bus case with `extra` appended to its devices
      static std::string jsonCase(const std::string& extra = "")
      {
        return R"({
          "params": {"freq_base": 60.0, "va_base": 100.0e6},
          "buses": [
            {"number": 1, "class": "Bus", "name": "1", "params": {"Vmin": 0.94, "Vmax": 1.06, "reference": true}},
            {"number": 2, "class": "Bus", "name": "2", "params": {"Vmin": 0.95, "Vmax": 1.05, "B": 0.1}}
          ],
          "devices": [
            {"class": "Branch", "id": "branch_1_2", "ports": {"bus1": 1, "bus2": 2}, "params": {"R": 0.01, "X": 0.1, "Smax": 0.6}},
            {"class": "Generator", "id": "gen_1", "ports": {"bus": 1}, "params": {"Pmax": 1.5, "c1": 12.0, "in_service": false}},
            {"class": "Load", "id": "load_2", "ports": {"bus": 2}, "params": {"P": 1.2, "Q": 0.3}})"
               + extra + "]}";
      }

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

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
        missing.generator[0].ports.clear();
        success *= configurationRejected([&]()
                                         { return SystemT(missing).verify(); });

        auto duplicate          = SystemTestData::data();
        duplicate.branch[1].id  = duplicate.branch[0].id;
        success                *= configurationRejected([&]()
                                         { return SystemT(duplicate).verify(); });

        auto unknown                                = SystemTestData::data();
        unknown.load[0].ports[OPF::LoadPorts::bus]  = 99;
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

        success *= data.branch.size() == 1 && data.branch[0].ports.at(OPF::BranchPorts::bus2) == 2;
        success *= isEqual(std::get<RealT>(data.branch[0].parameters.at(OPF::BranchParameters::Smax)), 0.6);
        success *= !data.branch[0].parameters.contains(OPF::BranchParameters::tap);

        success *= data.generator.size() == 1 && !std::get<bool>(data.generator[0].parameters.at(OPF::GeneratorParameters::in_service));
        success *= data.load.size() == 1;

        const auto machine  = parse(jsonCase(R"(, {"class": "Genrou", "id": "1_1_genrou", "ports": {"bus": 1}, "params": {"Xd": 1.8, "mva": 200.0}})"));
        success            *= machine.genrou.size() == 1 && machine.genrou[0].ports.at(OPF::GenrouPorts::bus) == 1;
        success            *= isEqual(std::get<RealT>(machine.genrou[0].parameters.at(OPF::GenrouParameters::mva)), 200.0);

        // Signal ids are read from the ports beside the bus numbers
        const auto controlled  = parse(jsonCase(R"(, {"class": "Genrou", "id": "1_1_genrou", "ports": {"bus": 1, "pmech": 4, "efd": 5}, "params": {}},
                                                    {"class": "Tgov1", "id": "1_1_tgov1", "ports": {"pmech": 4}, "params": {"R": 0.05}},
                                                    {"class": "Ieeet1", "id": "1_1_ieeet1", "ports": {"bus": 1, "efd": 5}, "params": {"Ka": 50.0}})"));
        success               *= controlled.genrou[0].signals.at(OPF::GenrouSignals::pmech) == 4;
        success               *= controlled.genrou[0].signals.at(OPF::GenrouSignals::efd) == 5;
        success               *= controlled.tgov1.size() == 1 && controlled.tgov1[0].signals.at(OPF::Governor::Tgov1Signals::pmech) == 4;
        success               *= controlled.ieeet1.size() == 1 && controlled.ieeet1[0].ports.at(OPF::Exciter::Ieeet1Ports::bus) == 1;
        success               *= controlled.ieeet1[0].signals.at(OPF::Exciter::Ieeet1Signals::efd) == 5;

        const auto others  = parse(jsonCase(R"(, {"class": "Gensal", "id": "1_1_gensal", "ports": {"bus": 1, "pmech": 4, "efd": 5}, "params": {"Xdp": 0.3}},
                                                {"class": "SexsPti", "id": "1_1_sexspti", "ports": {"bus": 1, "efd": 5}, "params": {"K": 100.0}},
                                                {"class": "GenClassical", "id": "2_1_genclassical", "ports": {"bus": 2}, "params": {"Xdp": 0.3}},
                                                {"class": "Regca", "id": "2_2_regca", "ports": {"bus": 2, "ipcmd": 6}, "params": {"sL": true}})"));
        success           *= others.gensal.size() == 1 && others.gensal[0].signals.at(OPF::GensalSignals::efd) == 5;
        success           *= others.sexspti.size() == 1 && others.sexspti[0].signals.at(OPF::Exciter::SexsPtiSignals::efd) == 5;
        success           *= others.genclassical.size() == 1 && others.genclassical[0].ports.at(OPF::GenClassicalPorts::bus) == 2;
        success           *= others.regca.size() == 1 && others.regca[0].signals.at(OPF::Converter::RegcaSignals::ipcmd) == 6;
        success           *= std::get<bool>(others.regca[0].parameters.at(OPF::Converter::RegcaParameters::sL));

        // A device that reads signals and gives one, and integer and boolean parameters
        const auto plant  = parse(jsonCase(R"(, {"class": "Regca", "id": "2_2_regca", "ports": {"bus": 2, "ipcmd": 6, "ir": 10}, "params": {}},
                                               {"class": "Reecb", "id": "2_2_reecb", "ports": {"bus": 2, "ipcmd": 6, "qext": 12}, "params": {"QFlag": true}},
                                               {"class": "Repca", "id": "2_2_repca", "ports": {"bus": 2, "ir": 10, "qext": 12}, "params": {"Kc": 0.5}},
                                               {"class": "Hygov", "id": "1_1_hygov", "ports": {"pmech": 4}, "params": {"Gv5": 1.0}},
                                               {"class": "GastPti", "id": "1_2_gastpti", "ports": {"pmech": 5}, "params": {"At": 0.9}},
                                               {"class": "Esdc1a", "id": "1_1_esdc1a", "ports": {"bus": 1, "efd": 5}, "params": {"UEL": 2, "exclim": false}})"));
        success          *= plant.regca[0].signals.at(OPF::Converter::RegcaSignals::ir) == 10;
        success          *= plant.reecb.size() == 1 && plant.reecb[0].ports.at(OPF::Controller::ReecbPorts::bus) == 2;
        success          *= plant.reecb[0].signals.at(OPF::Controller::ReecbSignals::ipcmd) == 6;
        success          *= plant.reecb[0].signals.at(OPF::Controller::ReecbSignals::qext) == 12;
        success          *= std::get<bool>(plant.reecb[0].parameters.at(OPF::Controller::ReecbParameters::QFlag));
        success          *= plant.repca.size() == 1 && plant.repca[0].signals.at(OPF::Controller::RepcaSignals::qext) == 12;
        success          *= isEqual(std::get<RealT>(plant.repca[0].parameters.at(OPF::Controller::RepcaParameters::Kc)), 0.5);
        success          *= plant.hygov.size() == 1 && plant.hygov[0].signals.at(OPF::Governor::HygovSignals::pmech) == 4;
        success          *= plant.gastpti.size() == 1 && plant.gastpti[0].signals.at(OPF::Governor::GastPtiSignals::pmech) == 5;
        success          *= plant.esdc1a.size() == 1 && plant.esdc1a[0].signals.at(OPF::Exciter::Esdc1aSignals::efd) == 5;
        success          *= std::get<IdxT>(plant.esdc1a[0].parameters.at(OPF::Exciter::Esdc1aParameters::UEL)) == 2;
        success          *= !std::get<bool>(plant.esdc1a[0].parameters.at(OPF::Exciter::Esdc1aParameters::exclim));

        // An unknown device class, parameter, and port
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Transformer", "id": "t", "ports": {}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"Pd": 1.0}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"node": 2}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Genrou", "id": "g", "ports": {"bus": 1}, "params": {"H": 3.0}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Tgov1", "id": "g", "ports": {"speed": 4}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Ieeet1", "id": "e", "ports": {"vref": 4}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Gensal", "id": "g", "ports": {"bus": 1}, "params": {"Xdpp": 0.2}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "GenClassical", "id": "g", "ports": {"bus": 1}, "params": {"H": 3.0}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Regca", "id": "c", "ports": {"bus": 1}, "params": {"Tg": 0.02}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "SexsPti", "id": "e", "ports": {"vref": 4}, "params": {}})"));

        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Reecb", "id": "c", "ports": {"pref": 4}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Reecb", "id": "c", "ports": {"bus": 1}, "params": {"Vref0": 1.0}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Repca", "id": "c", "ports": {"pext": 4}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Hygov", "id": "g", "ports": {"speed": 4}, "params": {}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "GastPti", "id": "g", "ports": {"pmech": 4}, "params": {"R": 0.05}})"));
        success *= throws<std::invalid_argument>(parse, jsonCase(R"(, {"class": "Esdc1a", "id": "e", "ports": {"vs": 4}, "params": {}})"));

        // A boolean real and a numeric service status are read, and rejected by the model
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(parse(jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"P": true}})"))); });
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(parse(jsonCase(R"(, {"class": "Load", "id": "l", "ports": {"bus": 2}, "params": {"in_service": 1}})"))); });

        return success.report(__func__);
      }

      /// A signal has one device that gives it, and a port that names it reads that device
      TestOutcome signals()
      {
        TestStatus success = true;

        success *= SystemT(SystemTestData::controllerData()).verify().passed();

        auto unknown                                                  = SystemTestData::controllerData();
        unknown.tgov1[0].signals[OPF::Governor::Tgov1Signals::pmech]  = 99;
        success                                                      *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(unknown); });

        auto missing = SystemTestData::controllerData();
        missing.ieeet1[0].signals.clear();
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(missing); });

        auto repeated                                          = SystemTestData::controllerData();
        repeated.genrou[1].signals[OPF::GenrouSignals::pmech]  = repeated.genrou[0].signals.at(OPF::GenrouSignals::pmech);
        success                                               *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(repeated); });

        // An electrical control reads its converter and gives its Volt/VAr reference to the plant control
        success *= SystemT(SystemTestData::plantData()).verify().passed();

        auto unread = SystemTestData::plantData();
        unread.reecb[0].signals.erase(OPF::Controller::ReecbSignals::qgen);
        success *= throws<std::invalid_argument>([&]()
                                                 { SystemT system(unread); });

        auto ungiven = SystemTestData::plantData();
        ungiven.reecb[0].signals.erase(OPF::Controller::ReecbSignals::qext);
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

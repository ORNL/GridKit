/**
 * @file SubsystemModelTests.hpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 * @brief Tests for hierarchical PhasorDynamics system models.
 *
 */
#pragma once

#include <exception>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelDataJSONParser.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using json = nlohmann::json;
    using Log  = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class SubsystemModelTests
    {
    private:
      using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
      using RealT      = typename ComponentT::RealT;
      using DataT      = PhasorDynamics::SystemModelData<RealT, IdxT>;
      using SystemT    = PhasorDynamics::SystemModel<ScalarT, IdxT>;
      using BusT       = PhasorDynamics::BusBase<ScalarT, IdxT>;

    public:
      SubsystemModelTests()  = default;
      ~SubsystemModelTests() = default;

      TestOutcome stateValidation()
      {
        TestStatus success  = true;
        const auto input    = readJson("SubsystemFlat.json");
        const auto state    = readJson("Subsystem.state.json");
        const auto rejected = [&](const json& point)
        {
          auto data = input.template get<DataT>();
          try
          {
            PhasorDynamics::applyState(point, data);
          }
          catch (const std::invalid_argument&)
          {
            return true;
          }
          return false;
        };

        auto invalid = state;
        invalid["devices"]["5"].erase("efd");
        success                               *= rejected(invalid);
        invalid                                = state;
        invalid["devices"]["5"]["speed"]       = true;
        success                               *= rejected(invalid);
        invalid                                = state;
        invalid["devices"]["6"]["pmech"]       = 0.3;
        success                               *= rejected(invalid);
        invalid                                = state;
        invalid["devices"]["6"]["unknown"]     = 0.0;
        success                               *= rejected(invalid);
        invalid                                = state;
        invalid["devices"]["4"]["in_service"]  = false;
        success                               *= rejected(invalid);
        invalid                                = state;
        invalid["buses"]["1"]["Vr"]            = false;
        success                               *= rejected(invalid);

        // An offline load with zero current is locally valid but breaks network balance.
        auto data               = input.template get<DataT>();
        invalid                 = state;
        invalid["devices"]["4"] = {{"in_service", false}, {"ir", 0.0}, {"ii", 0.0}};
        PhasorDynamics::applyState(invalid, data);
        SystemT system(data);
        bool    failed = false;
        try
        {
          system.allocate();
          failed = system.initialize() != 0;
        }
        catch (const std::runtime_error&)
        {
          failed = true;
        }
        success *= failed;
        return success.report(__func__);
      }

      /**
       * @brief Compare a flat system with the same system split into
       * hierarchical subsystems built programmatically.
       */
      TestOutcome flatVsHierarchical()
      {
        TestStatus success = true;

        // Data of each system of the hierarchical input without its
        // subsystems: top, A, B, C
        const json         input   = readJson("SubsystemHierarchical.json");
        const json&        b_input = input["subsystems"][1];
        std::vector<DataT> data;
        for (json system : {input, input["subsystems"][0], b_input, b_input["subsystems"][0]})
        {
          system.erase("subsystems");
          system["header"] = input["header"];
          system["params"] = input["params"];
          data.push_back(readData(system));
        }

        SystemT flat(readData(readJson("SubsystemFlat.json")));

        // The top system and B own (and delete) their subsystems. B contains
        // only bus 3 and C, so C gets branch 2 to bus 1.
        SystemT top(data[0]);
        auto*   a = new SystemT(data[1], {top.getBus(1)});
        auto*   b = new SystemT(data[2], {top.getBus(1)});
        auto*   c = new SystemT(data[3], {top.getBus(1), b->getBus(3)});
        b->addSubsystem(c);
        top.addSubsystem(a);
        top.addSubsystem(b);

        compareSystems(flat, top, success);

        return success.report(__func__);
      }

      /**
       * @brief Build the hierarchical system of flatVsHierarchical() from
       * hierarchical input data.
       */
      TestOutcome hierarchicalInput()
      {
        TestStatus success = true;

        const DataT top_data = readData(readJson("SubsystemHierarchical.json"));

        success *= top_data.subsystems.size() == 2;
        success *= top_data.subsystems[1].subsystems.size() == 1;
        success *= top_data.subsystems[1].subsystems[0].va_base == top_data.va_base;
        success *= top_data.level == 0;
        success *= top_data.subsystems[1].id == "B";
        success *= top_data.subsystems[1].level == 1;
        success *= top_data.subsystems[1].subsystems[0].id == "C";
        success *= top_data.subsystems[1].subsystems[0].level == 2;

        SystemT flat(readData(readJson("SubsystemFlat.json")));
        SystemT top(top_data);

        compareSystems(flat, top, success);

        return success.report(__func__);
      }

      /**
       * @brief Systems find components, branches and signals of their
       * subsystems by label or ID, but not those of sibling subsystems.
       */
      TestOutcome hierarchicalLookup()
      {
        TestStatus success = true;

        // Signal in subsystem C, added to any existing ones
        json  input             = readJson("SubsystemHierarchical.json");
        json& input_subsystem_b = input["subsystems"][1];
        json& input_subsystem_c = input_subsystem_b["subsystems"][0];
        input_subsystem_c["signals"].push_back({{"signal_id", 5}, {"name", "s"}});
        SystemT top(readData(input));

        auto* a = top.getSubsystem(0);
        auto* b = top.getSubsystem(1);
        auto* c = b->getSubsystem(0);

        // Bus IDs of each system's own buses
        success *= top.numBuses() == 1;
        success *= top.getBusId(0) == 1;
        success *= a->numBuses() == 1;
        success *= a->getBusId(0) == 2;
        success *= b->numBuses() == 1;
        success *= b->getBusId(0) == 3;
        success *= c->numBuses() == 1;
        success *= c->getBusId(0) == 4;

        // Labels in construction order
        success *= top.numComponents() == 0;
        success *= a->numComponents() == 1;
        success *= a->getComponentLabel(0) == "Branch_1";
        success *= c->numComponents() == 5;
        success *= c->getComponentLabel(0) == "Branch_2";
        success *= c->getComponentLabel(1) == "Branch_3";
        success *= c->getComponentLabel(2) == "LoadZ_4";
        success *= c->getComponentLabel(3) == "Genrou_5";
        success *= c->getComponentLabel(4) == "Tgov1_6";

        success *= top.getComponent("LoadZ_4") == c->getComponent(2);
        success *= b->getComponent("Branch_3") == c->getComponent(1);
        success *= top.getBranch("1") == a->getComponent(0);
        success *= top.getBranch("3") == c->getComponent(1);
        success *= top.getSignalNode(5) == c->getSignalNode(5);

        // Unknown labels and IDs, and those only in a sibling subsystem
        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the failed lookups below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= componentLookupThrows(top, "LoadZ_2");
        success *= componentLookupThrows(*a, "LoadZ_4");
        success *= branchLookupThrows(top, "4");
        success *= branchLookupThrows(*a, "3");
        success *= signalLookupThrows(top, 6);
        success *= signalLookupThrows(*a, 5);
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      TestOutcome signalInput()
      {
        TestStatus success = true;
        auto       data    = readData(readJson("SubsystemHierarchical.json"));
        SystemT    baseline(data);
        auto&      signals = data.subsystems[1].subsystems[0].signal;
        signals.push_back({"vr", 5});
        signals.push_back({"vi", 6});
        auto voltage = [](RealT t)
        { return 1.0 - t; };
        data.signal_inputs.emplace(5, voltage);
        SystemT top(data);
        auto*   vr = top.getSignalNode(5);
        top.addSignalInput(6, [](RealT t)
                           { return t; });

        // Existing component output, duplicate input and unknown signal.
        for (const auto id : {0U, 5U, 99U})
        {
          success *= throws<std::invalid_argument>([&]()
                                                   { top.addSignalInput(id, voltage); });
        }

        ScalarT value  = 2.0;
        IdxT    index  = 0;
        success       *= vr->assigned() && vr->linked() && vr->getVariableIndex() == INVALID_INDEX<IdxT>;
        success       *= throws<std::invalid_argument>([&]()
                                                 { vr->link(&value, &index); });
        success       *= throws<std::invalid_argument>([&]()
                                                 { vr->linkInput(&value); });
        vr->init(1.0);
        success *= throws<std::invalid_argument>([&]()
                                                 { vr->init(2.0); });
        success *= isEqual(vr->read(), 1.0);

        success *= baseline.allocate() == 0;
        success *= top.allocate() == 0;
        success *= top.size() == baseline.size();
        auto* c  = top.getSubsystem(1)->getSubsystem(0);
        c->updateTime(0.75, 0.0);
        success *= isEqual(vr->read(), 0.25) && isEqual(c->getSignalNode(6)->read(), 0.75);
        top.updateTime(0.25, 0.0);
        success *= isEqual(vr->read(), 0.75);
        success *= top.initialize() == 0;
        success *= isEqual(vr->read(), 1.0);
        return success.report(__func__);
      }

      /**
       * @brief A branch with an empty case-file ID can be looked up.
       */
      TestOutcome emptyIdLookup()
      {
        TestStatus success = true;

        json  input  = readJson("SubsystemFlat.json");
        json& device = input["devices"][0];
        device["id"] = "";

        SystemT    system(input.template get<DataT>());
        const IdxT first_device = 0;

        success *= system.getBranch("") == system.getComponent(first_device);

        return success.report(__func__);
      }

      /**
       * @brief Repeated IDs fail verification, in one system and across the
       * hierarchy.
       */
      TestOutcome duplicateIds()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the invalid inputs below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        const json flat         = readJson("SubsystemFlat.json");
        const json hierarchical = readJson("SubsystemHierarchical.json");

        // Bus number repeated in one system
        {
          json       input = flat;
          json&      buses = input["buses"];
          const json bus   = buses[0];
          buses.push_back(bus);

          success *= verifyReports(input, "Duplicate bus ID 1");
        }

        // Signal ID repeated in one system
        {
          json       input   = flat;
          json&      signals = input["signals"];
          const json signal  = signals[0];
          signals.push_back(signal);

          success *= verifyReports(input, "Duplicate signal ID 0");
        }

        // Device ID repeated per class in one system
        {
          json       input   = flat;
          json&      devices = input["devices"];
          const json device  = devices[0];
          devices.push_back(device);

          success *= verifyReports(input, "Duplicate component Branch_1");
        }

        // Empty device ID repeated per class in one system
        {
          json  input   = flat;
          json& devices = input["devices"];
          json  device  = devices[0];
          device["id"]  = "";
          devices.push_back(device);
          devices.push_back(device);

          success *= verifyReports(input, "Duplicate component Branch_");
        }

        // Bus number repeated in a parent and its subsystem (top and A)
        {
          json  input       = hierarchical;
          json& top_buses   = input["buses"];
          json& subsystem_a = input["subsystems"][0];
          json& a_buses     = subsystem_a["buses"];
          a_buses.push_back(top_buses[0]);

          success *= verifyReports(input, "Duplicate bus ID 1");
        }

        // Bus number repeated in a parent with its own subsystem (top and B, above C)
        {
          json  input       = hierarchical;
          json& top_buses   = input["buses"];
          json& subsystem_b = input["subsystems"][1];
          json& b_buses     = subsystem_b["buses"];
          b_buses.push_back(top_buses[0]);

          success *= verifyReports(input, "Duplicate bus ID 1");
        }

        // Bus number repeated in a sibling (A and B)
        {
          json  input       = hierarchical;
          json& subsystem_a = input["subsystems"][0];
          json& subsystem_b = input["subsystems"][1];
          json& a_buses     = subsystem_a["buses"];
          json& b_buses     = subsystem_b["buses"];
          a_buses.push_back(b_buses[0]);

          success *= verifyReports(input, "Duplicate bus ID 3");
        }

        // Bus number repeated in a sibling's subsystem (A and C)
        {
          json  input       = hierarchical;
          json& subsystem_a = input["subsystems"][0];
          json& subsystem_b = input["subsystems"][1];
          json& subsystem_c = subsystem_b["subsystems"][0];
          json& a_buses     = subsystem_a["buses"];
          json& c_buses     = subsystem_c["buses"];
          a_buses.push_back(c_buses[0]);

          success *= verifyReports(input, "Duplicate bus ID 4");
        }

        // Signal ID repeated across subsystems (A and C)
        {
          json  input       = hierarchical;
          json& subsystem_a = input["subsystems"][0];
          json& subsystem_b = input["subsystems"][1];
          json& subsystem_c = subsystem_b["subsystems"][0];
          json& a_signals   = subsystem_a["signals"];
          json& c_signals   = subsystem_c["signals"];
          a_signals         = json::array();
          a_signals.push_back(c_signals[0]);

          success *= verifyReports(input, "Duplicate signal ID 0");
        }

        // Device ID repeated per class across subsystems (Branch 1 in A and C)
        {
          json  input       = hierarchical;
          json& subsystem_b = input["subsystems"][1];
          json& subsystem_c = subsystem_b["subsystems"][0];
          json& c_devices   = subsystem_c["devices"];
          json& branch      = c_devices[0];
          branch["id"]      = "1";

          success *= verifyReports(input, "Duplicate component Branch_1");
        }

        // Subsystem ID repeated in siblings (A and A)
        {
          json  input       = hierarchical;
          json& subsystem_b = input["subsystems"][1];
          subsystem_b["id"] = "A";

          success *= verifyReports(input, "Duplicate subsystem ID A");
        }

        // Subsystem ID repeated across levels (A and C)
        {
          json  input       = hierarchical;
          json& subsystem_b = input["subsystems"][1];
          json& subsystem_c = subsystem_b["subsystems"][0];
          subsystem_c["id"] = "A";

          success *= verifyReports(input, "Duplicate subsystem ID A");
        }

        // Subsystem ID repeated in a parent and its subsystem (B and C)
        {
          json  input       = hierarchical;
          json& subsystem_b = input["subsystems"][1];
          json& subsystem_c = subsystem_b["subsystems"][0];
          subsystem_c["id"] = "B";

          success *= verifyReports(input, "Duplicate subsystem ID B");
        }

        // Buses, signals and devices repeated in subsystems added in code.
        // A default-built system does not own its subsystems.
        {
          const DataT data = flat.template get<DataT>();
          SystemT     top;
          SystemT     subsystem_a(data);
          SystemT     subsystem_b(data);
          top.addSubsystem(&subsystem_a);
          top.addSubsystem(&subsystem_b);

          success *= reportedOnce(top, "Duplicate bus ID 1");
          success *= reportedOnce(top, "Duplicate signal ID 0");
          success *= reportedOnce(top, "Duplicate component Branch_1");
          success *= allocationThrows(top);
        }

        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      /**
       * @brief Invalid hierarchies in the input data fail at construction.
       */
      TestOutcome invalidHierarchy()
      {
        TestStatus success = true;

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the invalid hierarchies below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        const json hierarchical = readJson("SubsystemHierarchical.json");
        json       input;

        // Device uses a bus of a sibling subsystem
        {
          input                    = hierarchical;
          json& subsystem_a        = input["subsystems"][0];
          json& branch             = subsystem_a["devices"][0];
          branch["ports"]["bus2"]  = 3;
          success                 *= constructionThrows(input);
        }

        // Device uses a signal of its parent
        const json signal_r         = {{"signal_id", 1}, {"name", "sr"}};
        const json signal_i         = {{"signal_id", 2}, {"name", "si"}};
        const json source           = {{"class", "ConstantSignalSource"},
                                       {"ports", {{"sr", 1}, {"si", 2}}},
                                       {"id", "1"},
                                       {"params", json::object()}};
        input                       = hierarchical;
        input["signals"]            = json::array({signal_r, signal_i});
        json& subsystem_with_source = input["subsystems"][0];
        subsystem_with_source["devices"].push_back(source);
        success *= constructionThrows(input);

        // Devices in a system with subsystems
        {
          input                = hierarchical;
          json& subsystem_b    = input["subsystems"][1];
          json& subsystem_c    = subsystem_b["subsystems"][0];
          json  load           = subsystem_c["devices"][2];
          load["ports"]["bus"] = 1;
          input["devices"].push_back(load);
          success *= constructionThrows(input);
        }

        // Programmatic hierarchy: devices and subsystems in one system
        {
          SystemT with_device(readData(readJson("SubsystemFlat.json")));
          SystemT with_subsystem;
          SystemT subsystem;
          SystemT other;
          with_subsystem.addSubsystem(&subsystem);

          bool add_subsystem_throws = false;
          try
          {
            with_device.addSubsystem(&other);
          }
          catch (const std::exception&)
          {
            add_subsystem_throws = true;
          }
          success *= add_subsystem_throws;

          bool add_component_throws = false;
          try
          {
            with_subsystem.addComponent(with_device.getComponent(0));
          }
          catch (const std::exception&)
          {
            add_component_throws = true;
          }
          success *= add_component_throws;
        }

        // Subsystem without an ID
        input = hierarchical;
        input["subsystems"][0].erase("id");
        success *= constructionThrows(input);

        // Subsystem with an empty ID
        {
          input             = hierarchical;
          json& subsystem_a = input["subsystems"][0];
          subsystem_a["id"] = "";

          success *= constructionThrows(input);
        }

        // Subsystem without a level
        input = hierarchical;
        input["subsystems"][0].erase("level");
        success *= constructionThrows(input);

        // Subsystem level not matching the hierarchy (grandchild at level 1)
        {
          input                 = hierarchical;
          json& subsystem_b     = input["subsystems"][1];
          json& subsystem_c     = subsystem_b["subsystems"][0];
          subsystem_c["level"]  = 1;
          success              *= constructionThrows(input);
        }

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      /**
       * @brief Subsystems must have their parent's system bases, which
       * setSystemBase() passes down the hierarchy.
       */
      TestOutcome systemBases()
      {
        TestStatus success = true;

        // Programmatically built systems do not own their subsystems.
        SystemT top;
        SystemT a;
        SystemT b;
        top.addSubsystem(&a);

        b.setSystemBase(50.0, 100.0e6);
        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected error from the mismatched bases below.
        // Use EVERYTHING to inspect that diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        try
        {
          a.addSubsystem(&b);
          success *= false;
        }
        catch (const std::exception&)
        {
        }
        Log::setVerbosity(previous_verbosity);

        // A gets the new bases from top, so B now fits.
        top.setSystemBase(50.0, 100.0e6);
        try
        {
          a.addSubsystem(&b);
        }
        catch (const std::exception&)
        {
          success *= false;
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /**
       * @brief Compare the hierarchical Jacobian with the flat one and with
       * DependencyTracking, and the subsystem Jacobians with the top-level
       * one, before and after a fault changes the Jacobian values.
       */
      TestOutcome jacobian()
      {
        using DependencyMap = DependencyTracking::Variable::DependencyMap;

        TestStatus success = true;

        SystemT flat(readData(readJson("SubsystemFlat.json")));
        SystemT top(readData(readJson("SubsystemHierarchical.json")));
        success *= top.numSubsystems() == 2 && top.getSubsystem(1)->numSubsystems() == 1;
        if (top.numSubsystems() != 2 || top.getSubsystem(1)->numSubsystems() != 1)
        {
          return success.report(__func__);
        }
        auto* a = top.getSubsystem(0);
        auto* b = top.getSubsystem(1);
        auto* c = b->getSubsystem(0);

        PhasorDynamics::SystemModel<DependencyTracking::Variable, IdxT> top_dt(
            readData(readJson("SubsystemHierarchical.json")));

        for (auto* system : {&flat, &top})
        {
          success *= system->allocate() == 0;
          success *= system->initialize() == 0;
        }
        success *= top_dt.allocate() == 0;
        success *= top_dt.initialize() == 0;

        const IdxT n = top.size();

        // Duplicate entries may be summed in a different order, and Enzyme
        // and DependencyTracking differentiate the governor's antiwindup
        // sigmoid with different formulas.
        const RealT tol = 100 * std::numeric_limits<RealT>::epsilon();

        // Nonzero alpha, so the Jacobians include the derivative terms.
        for (auto* system : {&flat, &top})
        {
          system->updateTime(0.0, 1.0);
        }
        top_dt.updateTime(0.0, 1.0);

        for (const bool fault : {false, true})
        {
          if (fault)
          {
            success *= flat.getBus(4)->setFault(true, 0.0, 0.01) == 0;
            success *= top.getBus(4)->setFault(true, 0.0, 0.01) == 0;
            success *= top_dt.getBus(4)->setFault(true, 0.0, 0.01) == 0;
          }
          for (auto* system : {&flat, &top})
          {
            success *= system->evaluateResidual() == 0;
            success *= system->evaluateJacobian() == 0;
          }
          success *= top_dt.evaluateResidual() == 0;
          success *= top_dt.evaluateJacobian() == 0;
          if (flat.getCsrJacobian() == nullptr || top.getCsrJacobian() == nullptr
              || top_dt.getCsrJacobian() == nullptr)
          {
            success *= false;
            return success.report(__func__);
          }

          // Both systems have the same ordering, see compareSystems().
          const auto jacobian_flat = MapFromCsr(flat.getCsrJacobian());
          const auto jacobian_top  = MapFromCsr(top.getCsrJacobian());
          const auto jacobian_dt   = MapFromCsr(top_dt.getCsrJacobian());
          for (IdxT row = 0; row < n; ++row)
          {
            success *= isEqual(jacobian_top[row], jacobian_flat[row]);
            success *= isEqual(jacobian_top[row], jacobian_dt[row], tol);
          }

          for (auto* subsystem : {a, b, c})
          {
            success *= subsystem->evaluateJacobian() == 0;
            if (subsystem->getCsrJacobian() == nullptr)
            {
              success *= false;
              return success.report(__func__);
            }

            // Subsystem Jacobian in global indices. Coupling with external
            // variables is not checked yet.
            const auto jacobian  = MapFromCsr(subsystem->getCsrJacobian());
            const IdxT begin     = subsystem->offset();
            const IdxT end       = begin + subsystem->size();
            success             *= static_cast<IdxT>(jacobian.size()) == end;
            if (static_cast<IdxT>(jacobian.size()) != end)
            {
              return success.report(__func__);
            }

            for (IdxT row = begin; row < end; ++row)
            {
              DependencyMap expected_row;
              DependencyMap actual_row;
              for (const auto& [column, value] : jacobian_top[row])
              {
                if (begin <= column && column < end)
                {
                  expected_row[column] = value;
                }
              }
              for (const auto& [column, value] : jacobian[row])
              {
                if (begin <= column && column < end)
                {
                  actual_row[column] = value;
                }
              }
              success *= isEqual(actual_row, expected_row, tol);
            }
          }
        }

        return success.report(__func__);
      }
#endif

    private:
      /// Read a JSON file copied next to the test executable
      static json readJson(const std::string& file_name)
      {
        std::ifstream file(file_name);
        return json::parse(file);
      }

      /// System data of an input, at the initial bus voltages of the test state
      static DataT readData(const json& input)
      {
        DataT data = input.template get<DataT>();
        PhasorDynamics::applyState(readJson("Subsystem.state.json"), data);
        return data;
      }

      /// Whether constructing a system from the input throws
      static bool constructionThrows(const json& input)
      {
        try
        {
          const DataT data = input.template get<DataT>();
          SystemT     system(data);
        }
        catch (const std::exception&)
        {
          return true;
        }
        return false;
      }

      /// Whether allocating `system` throws
      static bool allocationThrows(SystemT& system)
      {
        bool throws = false;
        try
        {
          system.allocate();
        }
        catch (const std::exception&)
        {
          throws = true;
        }
        return throws;
      }

      /// Whether verifying `system` reports `expected_error` exactly once,
      /// with or without a subsystem prefix
      static bool reportedOnce(const SystemT& system, const std::string& expected_error)
      {
        const auto checks = system.verify();

        IdxT reports = 0;
        for (const auto& error : checks.errors())
        {
          if (error.ends_with(expected_error))
          {
            ++reports;
          }
        }
        return reports == 1;
      }

      /// Whether a system builds from the input and verifying it reports
      /// `expected_error` exactly once
      static bool verifyReports(const json& input, const std::string& expected_error)
      {
        bool reported = false;
        try
        {
          const DataT data = input.template get<DataT>();
          SystemT     system(data);
          reported = reportedOnce(system, expected_error);
        }
        catch (const std::exception&)
        {
          reported = false;
        }
        return reported;
      }

      /// Whether looking up component `label` from `system` throws
      static bool componentLookupThrows(SystemT& system, const std::string& label)
      {
        bool throws = false;
        try
        {
          system.getComponent(label);
        }
        catch (const std::runtime_error&)
        {
          throws = true;
        }
        return throws;
      }

      /// Whether looking up branch `id` from `system` throws
      static bool branchLookupThrows(SystemT& system, const std::string& id)
      {
        bool throws = false;
        try
        {
          system.getBranch(id);
        }
        catch (const std::runtime_error&)
        {
          throws = true;
        }
        return throws;
      }

      /// Whether looking up signal `signal_id` from `system` throws
      static bool signalLookupThrows(SystemT& system, IdxT signal_id)
      {
        bool throws = false;
        try
        {
          system.getSignalNode(signal_id);
        }
        catch (const std::runtime_error&)
        {
          throws = true;
        }
        return throws;
      }

      /**
       * @brief Compare top = [bus 1 | A[bus 2] | B[bus 3 | C[bus 4, load, machine, governor]]]
       * with the flat system, before and after a fault on bus 4.
       */
      static void compareSystems(SystemT& flat, SystemT& top, TestStatus& success)
      {
        for (auto* system : {&flat, &top})
        {
          success *= system->allocate() == 0;
          success *= system->initialize() == 0;
        }

        success *= top.numSubsystems() == 2;
        if (top.numSubsystems() != 2)
        {
          return;
        }
        auto* a  = top.getSubsystem(0);
        auto* b  = top.getSubsystem(1);
        success *= b->numSubsystems() == 1;
        if (b->numSubsystems() != 1)
        {
          return;
        }
        auto* c = b->getSubsystem(0);

        // Branches have no variables, so both systems order variables as
        // buses 1-4, then the load, machine and governor.
        success *= a->offset() == top.getBus(1)->size();
        success *= a->size() == a->getBus(2)->size();
        success *= b->offset() == a->offset() + a->size();
        success *= b->size() == b->getBus(3)->size() + c->size();
        success *= c->offset() == b->offset() + b->getBus(3)->size();
        success *= c->size()
                   == c->getBus(4)->size() + c->getComponent(2)->size()
                          + c->getComponent(3)->size() + c->getComponent(4)->size();
        success *= top.size() == top.getBus(1)->size() + a->size() + b->size();
        success *= top.size() == flat.size();
        if (top.size() != flat.size())
        {
          return;
        }

        // External buses
        BusT* bus1  = top.getBus(1);
        BusT* bus3  = b->getBus(3);
        success    *= a->getExternalBuses() == std::vector<BusT*>{bus1};
        success    *= b->getExternalBuses() == std::vector<BusT*>{bus1};
        success    *= c->getExternalBuses() == std::vector<BusT*>{bus1, bus3};

        // The top system finds subsystem buses.
        success *= top.getBus(3) == bus3;
        success *= top.getBus(4) == c->getBus(4);

        for (const bool fault : {false, true})
        {
          if (fault)
          {
            success *= flat.getBus(4)->setFault(true, 0.0, 0.01) == 0;
            success *= top.getBus(4)->setFault(true, 0.0, 0.01) == 0;
          }

          for (auto* system : {&flat, &top})
          {
            success *= system->evaluateResidual() == 0;
          }
          const auto* f_flat = flat.getResidual().getData();
          const auto* f_top  = top.getResidual().getData();
          for (IdxT variable = 0; variable < flat.size(); ++variable)
          {
            success *= isEqual(f_top[variable], f_flat[variable]);
          }
        }
      }
    };
  } // namespace Testing
} // namespace GridKit

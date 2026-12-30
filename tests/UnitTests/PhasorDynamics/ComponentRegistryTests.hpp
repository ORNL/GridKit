#pragma once

#include <stdexcept>
#include <string>

#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class ComponentRegistryTests
    {
    private:
      using ScalarT     = scalar_type;
      using IdxT        = index_type;
      using RealT       = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using BranchT     = PhasorDynamics::Branch<ScalarT, IdxT>;
      using BranchDataT = PhasorDynamics::BranchData<RealT, IdxT>;
      using RegistryT   = PhasorDynamics::ComponentRegistry<ScalarT, IdxT>;
      using Log         = Utilities::Logger;

    public:
      /**
       * @brief Check the entry of a library model and an unknown device class.
       *
       * @return Pass if the entry holds the manifest names and an unknown
       * device class is rejected.
       */
      TestOutcome library()
      {
        TestStatus success = true;

        const auto& registry = RegistryT::instance();
        const auto& entry    = registry.at("Branch");

        success *= entry.parameters.contains("X");
        success *= !entry.parameters.contains("H");
        success *= entry.buses.contains("bus1");
        success *= entry.inputs.empty();
        success *= entry.monitors.contains("p1");
        success *= entry.initial_values.contains("tap");
        success *= entry.create != nullptr;

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected invalid device class error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        const auto unknown_class = [&]()
        {
          (void) registry.at("NoSuchClass");
        };
        success *= throws<std::runtime_error>(unknown_class);
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      /**
       * @brief Check the conversion of model data to device data and back.
       *
       * @return Pass if every entry keeps its name and value and an unknown
       * name is rejected.
       */
      TestOutcome conversion()
      {
        using namespace PhasorDynamics;

        TestStatus success = true;

        BranchDataT branch;
        branch.disambiguation_string                    = "L1";
        branch.buses[BranchBuses::bus1]                 = 1;
        branch.buses[BranchBuses::bus2]                 = 2;
        branch.parameters[BranchParameters::X]          = RealT{0.25};
        branch.initial_values[BranchInitialValues::tap] = RealT{1.0};
        branch.monitored_variables.insert(BranchMonitorableVariables::p1);

        const auto device = deviceData(BRANCH_MANIFEST, branch);

        success *= device.device_class == "Branch";
        success *= device.label() == "Branch_L1";
        success *= device.buses.at("bus1") == 1;
        success *= device.buses.at("bus2") == 2;
        success *= std::get<RealT>(device.parameters.at("X")) == RealT{0.25};
        success *= std::get<RealT>(device.initial_values.at("tap")) == RealT{1.0};
        success *= device.monitored_variables.contains("p1");

        const auto data = componentData<BranchDataT>(device);

        success *= data.disambiguation_string == branch.disambiguation_string;
        success *= data.buses == branch.buses;
        success *= data.parameters == branch.parameters;
        success *= data.initial_values == branch.initial_values;
        success *= data.monitored_variables == branch.monitored_variables;

        // Model data built in code without an ID is not looked up
        success *= deviceData(BRANCH_MANIFEST, BranchDataT{}).label().empty();

        auto unknown                     = device;
        unknown.parameters["NoSuchName"] = RealT{1.0};

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected unknown entry error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        const auto unknown_name = [&]()
        {
          (void) componentData<BranchDataT>(unknown);
        };
        success *= throws<std::runtime_error>(unknown_name);
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      /**
       * @brief Check a model added under a new device class.
       *
       * @return Pass if a system builds the model from device data of that
       * class, in case order, and the same class cannot be added twice.
       */
      TestOutcome addModel()
      {
        using namespace PhasorDynamics;

        TestStatus success = true;

        auto manifest       = BRANCH_MANIFEST;
        manifest.class_name = "Line";

        auto& registry = RegistryT::instance();
        registry.template add<BranchT, BranchDataT>(manifest);

        success *= registry.at("Line").parameters == registry.at("Branch").parameters;

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected repeated device class error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        const auto add_again = [&]()
        {
          registry.template add<BranchT, BranchDataT>(manifest);
        };
        success *= throws<std::runtime_error>(add_again);
        Log::setVerbosity(previous_verbosity);

        SystemModelData<RealT, IdxT> data;
        data.bus.resize(2);
        data.bus[0].bus_id   = 1;
        data.bus[0].bus_type = BusData<RealT, IdxT>::BusType::DEFAULT;
        data.bus[1].bus_id   = 2;
        data.bus[1].bus_type = BusData<RealT, IdxT>::BusType::DEFAULT;

        DeviceData<RealT, IdxT> line;
        line.device_class          = "Line";
        line.disambiguation_string = "L1";
        line.buses["bus1"]         = 1;
        line.buses["bus2"]         = 2;
        line.parameters["X"]       = RealT{0.25};

        auto branch                  = line;
        branch.device_class          = "Branch";
        branch.disambiguation_string = "B1";

        data.devices = {line, branch};

        SystemModel<ScalarT, IdxT> system(data);
        success *= system.allocate() == 0;

        auto* component  = system.getComponent(std::string("Line_L1"));
        success         *= dynamic_cast<BranchT*>(component) != nullptr;

        // Devices are built in case order
        const IdxT first_device  = 0;
        const IdxT second_device = 1;

        success *= component == system.getComponent(first_device);
        success *= system.getBranch("B1") == system.getComponent(second_device);

        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit

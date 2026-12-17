#pragma once

#include <sstream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/DefiniteTimeRelay/DefiniteTimeRelay.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <class ScalarT, typename IdxT>
    class DefiniteTimeRelayTests
    {
      using RealT  = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using RelayT = PhasorDynamics::Relay::DefiniteTimeRelay<ScalarT, IdxT>;
      using DataT  = PhasorDynamics::Relay::DefiniteTimeRelayData<RealT, IdxT>;
      using Input  = typename DataT::SignalInputs;
      using Output = typename DataT::SignalOutputs;
      using Param  = typename DataT::Parameters;
      using NodeT  = PhasorDynamics::SignalNode<ScalarT, IdxT>;

      static DataT relayData()
      {
        DataT data;
        data.parameters[Param::Mpickup] = 0.9;
        data.parameters[Param::Mref]    = 1.0;
        data.parameters[Param::Ttrip]   = 0.1;
        data.parameters[Param::Tr]      = 0.2;
        data.parameters[Param::Ts]      = 0.01;
        return data;
      }

    public:
      TestOutcome configuration()
      {
        TestStatus success = true;
        ScalarT    m       = 1.0;
        IdxT       index   = INVALID_INDEX<IdxT>;
        NodeT      mr, mi, trip;
        mr.link(&m, &index);
        RelayT relay(relayData());
        relay.getPorts().out[Output::trip].connect(&trip);
        relay.allocate();
        success *= !relay.verify().passed();
        relay.getPorts().in[Input::mr].connect(&mr);
        success *= relay.verify().passed();
        relay.getPorts().in[Input::mi].connect(&mi);
        success *= !relay.verify().passed();

        auto       data  = relayData();
        const auto build = [&]()
        {
          NodeT  output;
          RelayT invalid(data);
          invalid.getPorts().in[Input::mr].connect(&mr);
          invalid.getPorts().out[Output::trip].connect(&output);
          invalid.allocate();
          return invalid.verify();
        };
        data.parameters[Param::Mpickup]  = 1.0;
        success                         *= configurationRejected(build);
        data.parameters[Param::Mpickup]  = 0.9;
        data.parameters[Param::Ttrip]    = 0.0;
        success                         *= configurationRejected(build);
        data.parameters.erase(Param::Ttrip);
        success *= configurationRejected(build);
        return success.report(__func__);
      }

      TestOutcome pickupAndReset()
      {
        TestStatus success = true;
        for (bool lockout : {true, false})
        {
          auto data = relayData();
          if (!lockout)
          {
            data.parameters[Param::Lockout] = false;
          }

          ScalarT m     = 0.8;
          IdxT    index = INVALID_INDEX<IdxT>;
          NodeT   mr, trip;
          mr.link(&m, &index);
          RelayT relay(data);
          relay.getPorts().in[Input::mr].connect(&mr);
          relay.getPorts().out[Output::trip].connect(&trip);
          relay.allocate();
          success *= relay.initialize() == 0;
          success *= isEqual(relay.yp().getData()[0], 10.0);
          success *= isEqual(trip.read(), 0.0);
          relay.evaluateResidual();
          success *= isEqual(relay.getResidual().getData()[0], 0.0);
          success *= isEqual(relay.getResidual().getData()[1], 0.0);

          // Lost pickup resets travel before a trip. Only lockout holds a trip.
          m = 1.0;
          relay.yp().setToZero();
          relay.y().getData()[0] = 0.5;
          relay.evaluateResidual();
          success                *= isEqual(relay.getResidual().getData()[0], -2.5);
          relay.y().getData()[1]  = 1.0;
          relay.evaluateResidual();
          success *= isEqual(trip.read(), 1.0);
          success *= isEqual(relay.getResidual().getData()[0], lockout ? 0.0 : -2.5);
          success *= isEqual(relay.getResidual().getData()[1], lockout ? 0.0 : -100.0);
        }
        return success.report(__func__);
      }

      TestOutcome branchCurrent()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        auto data = parseSystemModelData(std::istringstream{R"({
          "header":{"case_name":"Relay","case_description":"","case_comments":""},
          "params":{"freq_base":60,"va_base":100000000},
          "buses":[{"number":1,"name":"A","class":"Bus","params":{}},
                   {"number":2,"name":"B","class":"Bus","params":{}}],
          "signals":[{"name":"ir1","signal_id":1},{"name":"ii1","signal_id":2},{"name":"trip1","signal_id":3},
                     {"name":"ir2","signal_id":4},{"name":"ii2","signal_id":5},{"name":"trip2","signal_id":6}],
          "devices":[
            {"class":"Branch","id":"L","params":{"X":0.1},
             "ports":{"bus1":1,"bus2":2,"ir1":1,"ii1":2,"trip1":3,"ir2":4,"ii2":5,"trip2":6}},
            {"class":"DefiniteTimeRelay","id":"R1",
             "params":{"Mpickup":2.5,"Mref":0.0,"Ttrip":0.1,"Tr":0.2,"Ts":0.01,"Lockout":false},
             "ports":{"mr":1,"mi":2,"trip":3},"mon":["m","x","trip"]},
            {"class":"DefiniteTimeRelay","id":"R2",
             "params":{"Mpickup":2.5,"Mref":0.0,"Ttrip":0.1,"Tr":0.2,"Ts":0.01},
             "ports":{"mr":4,"mi":5,"trip":6}}]
        })"});

        data.bus[0].initial_values[BusInitialValues::Vr] = 1.0;
        data.bus[0].initial_values[BusInitialValues::Vi] = 0.3;
        data.bus[1].initial_values[BusInitialValues::Vr] = 0.6;
        data.bus[1].initial_values[BusInitialValues::Vi] = 0.0;

        SystemModel<ScalarT, IdxT> system(data);
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.size() == 8;

        const auto travel = system.getComponent("DefiniteTimeRelay_R1")->getVariableIndex(static_cast<IdxT>(Relay::DefiniteTimeRelayInternalVariables::X));
        const auto trip1  = system.getSignalNode(3)->getVariableIndex();
        const auto trip2  = system.getSignalNode(6)->getVariableIndex();

        success *= isEqual(system.yp().getData()[travel], 10.0);

#ifdef GRIDKIT_ENABLE_ENZYME
        SystemModel<DependencyTracking::Variable, IdxT> reference(data);
        success *= reference.allocate() == 0;
        success *= reference.initialize() == 0;
        system.updateTime(0.0, 2.0);
        reference.updateTime(0.0, 2.0);

        // At half trip the measured magnitude is exactly at pickup.
        // Both current components depend on the bus voltages and the trip.
        for (double s : {0.0, 0.5, 1.0})
        {
          system.y().getData()[travel] = 0.99;
          system.y().getData()[trip1]  = s;
          reference.y().getData()[travel].setValue(0.99);
          reference.y().getData()[trip1].setValue(s);

          success *= system.evaluateResidual() == 0;
          success *= reference.evaluateResidual() == 0;
          success *= system.evaluateJacobian() == 0;
          success *= reference.evaluateJacobian() == 0;

          const auto actual   = MapFromCsr(system.getCsrJacobian());
          const auto expected = MapFromCsr(reference.getCsrJacobian());
          if (s == 0.5)
          {
            success *= actual[travel].at(trip1) < 0.0;
          }
          for (IdxT row = 0; row < system.size(); ++row)
          {
            success *= isEqual(actual[row], expected[row], 1e-11);
          }
        }
#endif
        // Both ends must be closed before either relay samples its initial current.
        system.y().getData()[trip1] = 1.0;
        system.y().getData()[trip2] = 1.0;

        success *= isEqual(system.getSignalNode(1)->read(), 0.0);
        success *= isEqual(system.getSignalNode(2)->read(), 0.0);
        success *= system.initialize() == 0;
        success *= isEqual(system.yp().getData()[travel], 10.0);
        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit

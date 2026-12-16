#pragma once

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/InverseTimeRelay/InverseTimeRelay.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class InverseTimeRelayTests
    {
      using ScalarT   = scalar_type;
      using IdxT      = index_type;
      using RealT     = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using RelayT    = PhasorDynamics::Relay::InverseTimeRelay<ScalarT, IdxT>;
      using DataT     = PhasorDynamics::Relay::InverseTimeRelayData<RealT, IdxT>;
      using Parameter = typename DataT::Parameters;
      using Input     = typename DataT::SignalInputs;
      using Output    = typename DataT::SignalOutputs;

      static DataT relayData()
      {
        DataT data;
        data.parameters = {{Parameter::pickup, 1.0},
                           {Parameter::TD, 2.0},
                           {Parameter::A, 0.25},
                           {Parameter::B, 0.5},
                           {Parameter::alpha, 2.0},
                           {Parameter::tr, 1.0},
                           {Parameter::Ts, 0.01}};
        return data;
      }

    public:
      TestOutcome configuration()
      {
        TestStatus success = true;
        auto       data    = relayData();
        RelayT     relay(data);
        success *= relay.size() == 2;
        success *= relay.getMonitor() != nullptr;

        PhasorDynamics::SignalNode<ScalarT, IdxT> input_real, input_imag, trip;
        IdxT                                      index = INVALID_INDEX<IdxT>;
        ScalarT                                   value = 0.0;
        input_real.link(&value, &index);
        input_imag.link(&value, &index);
        relay.getPorts().out[Output::trip].connect(&trip);
        relay.getPorts().in[Input::input_real].connect(&input_real);
        relay.allocate();
        success *= !relay.verify().passed();
        relay.getPorts().in[Input::input_imag].connect(&input_imag);
        success *= relay.verify().passed();

        success *= input_real.derivatives().empty();
        success *= input_imag.derivatives().empty();

        data.parameters.erase(Parameter::B);
        success *= throws<std::invalid_argument>([&]
                                                 { RelayT invalid(data); });
        return success.report(__func__);
      }

      TestOutcome signalInputs()
      {
        TestStatus                                success = true;
        PhasorDynamics::SignalNode<ScalarT, IdxT> input_real, input_imag, trip;
        ScalarT                                   real       = 1.2;
        ScalarT                                   imag       = 1.6;
        IdxT                                      real_index = 2;
        IdxT                                      imag_index = 3;
        input_real.link(&real, &real_index);
        input_imag.link(&imag, &imag_index);

        RelayT relay(relayData());
        relay.getPorts().in[Input::input_real].connect(&input_real);
        relay.getPorts().in[Input::input_imag].connect(&input_imag);
        relay.getPorts().out[Output::trip].connect(&trip);
        relay.allocate();
        relay.setSignalIndices();
        success *= relay.initialize() == 0;
        success *= trip.getVariableIndex() == relay.getVariableIndex(1);
        success *= isEqual(trip.read(), 0.0);
        success *= isEqual(relay.yp().getData()[0], 6.0 / 7.0, 1e-12);
        relay.evaluateResidual();
        const auto* f  = relay.getResidual().getData();
        success       *= isEqual(f[0], 0.0);
        success       *= isEqual(f[1], 0.0);

        relay.y().getData()[0] = 0.4;
        relay.y().getData()[1] = 0.25;
        relay.yp().setToZero();
        relay.evaluateResidual();
        success *= isEqual(f[0], 0.75 * 6.0 / 7.0, 1e-12);
        success *= isEqual(f[1], 25.0, 1e-12);

#ifdef GRIDKIT_ENABLE_ENZYME
        relay.updateTime(0.0, 7.0);
        relay.evaluateJacobian();
        relay.constructCsr();
        auto J   = MapFromCsr(relay.getCsrJacobian());
        success *= isEqual(J[0][0], -7.0, 1e-12);
        success *= isEqual(J[0][1], -6.0 / 7.0, 1e-12);
        success *= isEqual(J[0][real_index], 0.75 * 0.25 * real / (1.75 * 1.75), 1e-12);
        success *= isEqual(J[0][imag_index], 0.75 * 0.25 * imag / (1.75 * 1.75), 1e-12);
#endif

        // At full travel both the set and hold terms are one half.
        relay.y().getData()[0] = 1.0;
        relay.evaluateResidual();
        success *= isEqual(f[1], 50.0, 1e-12);

        // Pickup, timed reset, lockout, and the smooth lower travel limit.
        relay.y().getData()[0] = 0.4;
        real                   = 0.6;
        imag                   = 0.8;
        relay.evaluateResidual();
        success *= isEqual(f[0], 0.0, 1e-12);

        real = imag = 0.0;
        relay.evaluateResidual();
        success                *= isEqual(f[0], -0.375, 1e-12);
        // Lockout continues even if the input disappears before s reaches 1/2.
        relay.y().getData()[1]  = 0.4;
        relay.evaluateResidual();
        success                *= isEqual(f[1], 60.0, 1e-12);
        relay.y().getData()[1]  = 1.0;
        relay.evaluateResidual();
        success *= isEqual(f[0], 0.0);
        success *= isEqual(f[1], 0.0);
        relay.initialize();
        success *= isEqual(relay.yp().getData()[0], -0.25, 1e-12);
        return success.report(__func__);
      }
    };
  } // namespace Testing
} // namespace GridKit

#pragma once

#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/BusToSignalAdapter/BusToSignalAdapter.hpp>
#include <GridKit/Model/PhasorDynamics/BusToSignalAdapter/BusToSignalAdapterData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class BusToSignalAdapterTests
    {
    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using AdapterT   = PhasorDynamics::BusToSignalAdapter<ScalarT, IdxT>;
      using RealT      = typename AdapterT::RealT;
      using BusT       = PhasorDynamics::Bus<ScalarT, IdxT>;
      using ComponentT = PhasorDynamics::Component<ScalarT, IdxT>;
      using SignalT    = PhasorDynamics::SignalNode<ScalarT, IdxT>;

    public:
      BusToSignalAdapterTests()  = default;
      ~BusToSignalAdapterTests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        auto* bus = new BusT(1.0, 0.0);

        ComponentT* adapter = new AdapterT(bus);

        success *= (adapter != nullptr);

        if (adapter)
        {
          delete adapter;
        }
        delete bus;

        return success.report(__func__);
      }

      TestOutcome residual()
      {
        TestStatus success = true;

        ScalarT Vr{10.0}; ///< Bus real voltage
        ScalarT Vi{20.0}; ///< Bus imaginary voltage

        const ScalarT Ir_ref{-5.0}; ///< Solution real current
        const ScalarT Ii_ref{0.0};  ///< Solution imaginary current
        ScalarT       Ir{Ir_ref};
        ScalarT       Ii{Ii_ref};

        auto bus = BusT(Vr, Vi);
        bus.allocate();
        bus.initialize();

        auto vr_sig = SignalT({.name = "vr", .signal_id = 0});
        auto vi_sig = SignalT({.name = "vi", .signal_id = 1});
        auto ir_sig = SignalT({.name = "ir", .signal_id = 2});
        auto ii_sig = SignalT({.name = "ii", .signal_id = 3});

        IdxT ir_index{INVALID_INDEX<IdxT>};
        IdxT ii_index{INVALID_INDEX<IdxT>};
        ir_sig.set(&Ir, &ir_index);
        ii_sig.set(&Ii, &ii_index);

        using namespace GridKit::PhasorDynamics;
        constexpr auto VREAL = BusToSignalAdapterInternalVariables::VREAL;
        constexpr auto VIMAG = BusToSignalAdapterInternalVariables::VIMAG;
        constexpr auto IREAL = BusToSignalAdapterExternalVariables::IREAL;
        constexpr auto IIMAG = BusToSignalAdapterExternalVariables::IIMAG;

        auto adapter = AdapterT(&bus);
        adapter.getSignals().template assignSignalNode<VREAL>(&vr_sig);
        adapter.getSignals().template assignSignalNode<VIMAG>(&vi_sig);
        adapter.getSignals().template attachSignalNode<IREAL>(&ir_sig);
        adapter.getSignals().template attachSignalNode<IIMAG>(&ii_sig);
        adapter.allocate();
        success *= (adapter.verify() == 0);
        success *= (vr_sig.read() == Vr);
        success *= (vi_sig.read() == Vi);

        adapter.evaluateResidual();
        success *= (bus.Ir() == Ir_ref);
        success *= (bus.Ii() == Ii_ref);

        return success.report(__func__);
      }
    };

  } // namespace Testing
} // namespace GridKit

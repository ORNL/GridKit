#include <iomanip>
#include <iostream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class GovernorTgov1Tests
    {
    private:
      using RealT                   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using real_type               = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      static constexpr ScalarT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

      /// A unit mechanical power at synchronous speed with the default droop
      static PhasorDynamics::Governor::Tgov1Data<RealT, IdxT> makeData()
      {
        using InitialValue = PhasorDynamics::Governor::Tgov1InitialValues;

        PhasorDynamics::Governor::Tgov1Data<RealT, IdxT> data;
        data.initial_values[InitialValue::pmech] = 1.0;
        data.initial_values[InitialValue::pref]  = 0.05;
        return data;
      }

    public:
      GovernorTgov1Tests()  = default;
      ~GovernorTgov1Tests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT> bus(1.0, 0.0);

        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT>* gov =
            new PhasorDynamics::Governor::Tgov1<ScalarT, IdxT>(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});

        success *= (gov != nullptr);

        if (gov)
        {
          delete gov;
        }

        return success.report(__func__);
      }

      /**
       * For Tgov:
       * This section is the updated residual, not residual initialization.
       */

      TestOutcome residual()
      {
        TestStatus success = true;

        using BusType      = PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        PhasorDynamics::Bus<ScalarT, IdxT>      bus(busdata);
        Signals::SignalConnector<ScalarT, IdxT> pmech;
        Signals::SignalConnector<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>   gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(makeData());
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        // Test answer keys
        const std::vector<ScalarT> res_answer = {-0.15, -2.0};

        bus.allocate();
        gen.allocate();
        gov.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        bus.evaluateResidual();
        gen.gather();
        gen.evaluateResidual();
        gov.gather();
        gov.evaluateResidual();

        // Set variable values matching the answer key
        auto* y  = gov.y().getData();
        auto* yp = gov.yp().getData();

        y[0] = 0.25; // xturb
        y[1] = 1.0;  // pv

        // Set derivative values matching the answer key
        yp[0] = 0.25; // xturb_dot
        yp[1] = 2.0;  // pv_dot

        gov.y().setDataUpdated();
        gov.yp().setDataUpdated();
        gov.gather();
        gov.evaluateResidual();
        success                   *= isEqual(pmech.read(), static_cast<ScalarT>(0.5), tol_);
        auto&       residual       = gov.getResidual();
        const auto* residual_data  = residual.getData();

        for (size_t i = 0; i < res_answer.size(); ++i)
        {
          if (!isEqual(residual_data[i], res_answer[i], tol_))
          {
            std::cout << "Incorrect result for residual " << i << ": "
                      << residual_data[i] << " != " << res_answer[i] << "\n";
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks residual evaluation.
       *
       * The test instantiates and initializes Genrou model. Properly
       * initialized model should have residual equal to zero within machine
       * precision.
       *
       * @return TestOutcome - whether test was successful
       *
       * (Verifies the residual evaluates to zero for the initial conditions)
       */
      TestOutcome zeroInitialResidual()
      {
        TestStatus success = true;

        using BusType      = typename PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        PhasorDynamics::Bus<ScalarT, IdxT>      bus(busdata);
        Signals::SignalConnector<ScalarT, IdxT> pmech;
        Signals::SignalConnector<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>   gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(makeData());
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        bus.evaluateResidual();
        gen.gather();
        gen.evaluateResidual();
        gov.gather();
        gov.evaluateResidual();

        // Require results to be within machine precision
        auto tol = 10 * std::numeric_limits<RealT>::epsilon();

        const auto& f      = gov.getResidual();
        const auto* f_data = f.getData();
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol))
            success = false;
        }

        return success.report(__func__);
      }

      /// A valve position outside its limits starts at the nearest limit, which
      /// is not a steady state
      TestOutcome valveLimits()
      {
        using Tgov1DataT = PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>;
        using Parameter  = typename Tgov1DataT::Parameters;
        using Initial    = typename Tgov1DataT::InitialValues;
        using Internal   = PhasorDynamics::Governor::Tgov1InternalVariables;

        TestStatus success = true;

        // The reference equals the mechanical power, so only the limits change the valve
        const auto check = [&](RealT power, RealT valve)
        {
          Tgov1DataT data;
          data.parameters[Parameter::R]       = 1.0;
          data.parameters[Parameter::T1]      = 0.5;
          data.parameters[Parameter::Pvmin]   = 0.2;
          data.parameters[Parameter::Pvmax]   = 0.8;
          data.initial_values[Initial::pmech] = power;
          data.initial_values[Initial::pref]  = power;

          Signals::SignalConnector<ScalarT, IdxT>        pmech;
          PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(data);
          gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
          success *= gov.allocate() == 0;
          success *= gov.initialize() == 0;
          success *= isEqual(pmech.read(), power, tol_);
          gov.gather();
          success *= gov.evaluateResidual() == 0;

          const auto PV  = static_cast<size_t>(Internal::PV);
          success       *= isEqual(gov.y().getData()[PV], valve, tol_);
          success       *= isEqual(pmech.read(), valve, tol_);
        };

        check(0.1, 0.2);
        check(0.5, 0.5);
        check(0.9, 0.8);

        return success.report(__func__);
      }

      TestOutcome accessors()
      {
        TestStatus success = true;
        success.skipTest();

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      /**
       * A test case to verify Jacobian values
       */
      TestOutcome jacobian()
      {
        TestStatus success = true;

        using BusType      = PhasorDynamics::BusData<ScalarT, IdxT>::BusType;
        using GenrouDataT  = PhasorDynamics::GenrouData<ScalarT, IdxT>;
        using Parameter    = typename GenrouDataT::Parameters;
        using InitialValue = typename GenrouDataT::InitialValues;
        using Buses        = typename GenrouDataT::Buses;

        PhasorDynamics::BusData<ScalarT, IdxT> busdata;
        busdata.bus_id   = 0;
        busdata.bus_type = BusType::DEFAULT;

        busdata.initial_values[PhasorDynamics::BusInitialValues::Vr] = 1.0;
        busdata.initial_values[PhasorDynamics::BusInitialValues::Vi] = 0.0;

        PhasorDynamics::GenrouData<ScalarT, IdxT> gendata;
        gendata.buses[Buses::bus] = 0;

        gendata.parameters[Parameter::H]     = 3.;
        gendata.parameters[Parameter::D]     = 0.;
        gendata.parameters[Parameter::Ra]    = 0.;
        gendata.parameters[Parameter::Tdop]  = 7.;
        gendata.parameters[Parameter::Tdopp] = .04;
        gendata.parameters[Parameter::Tqopp] = .05;
        gendata.parameters[Parameter::Tqop]  = .75;
        gendata.parameters[Parameter::Xd]    = 2.1;
        gendata.parameters[Parameter::Xdp]   = 0.2;
        gendata.parameters[Parameter::Xdpp]  = 0.18;
        gendata.parameters[Parameter::Xq]    = 0.5;
        gendata.parameters[Parameter::Xqp]   = 0.5;
        gendata.parameters[Parameter::Xqpp]  = 0.18;
        gendata.parameters[Parameter::Xl]    = 0.15;
        gendata.parameters[Parameter::S10]   = 0.;
        gendata.parameters[Parameter::S12]   = 0.;

        // Terminal current of 1 + j0.05013 p.u. at the 1 + j0 bus
        gendata.initial_values[InitialValue::ir] = 1.;
        gendata.initial_values[InitialValue::ii] = -0.05013;

        /// Jacobian via DependencyTracking
        std::vector<DependencyTracking::Variable::DependencyMap> dependency_tracking_jacobian = DependencyTrackingJacobian(busdata, gendata);

        /// Jacobian via Enzyme
        std::vector<DependencyTracking::Variable::DependencyMap> enzyme_jacobian = EnzymeJacobian(busdata, gendata);

        /// Compare DependencyTracking dependencies to Enzyme's
        auto tol = 10 * std::numeric_limits<RealT>::epsilon();
        for (size_t i = 0; i < dependency_tracking_jacobian.size(); ++i)
        {
          success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i], tol));
        }
        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian(
          PhasorDynamics::BusData<ScalarT, IdxT>    busdata,
          PhasorDynamics::GenrouData<ScalarT, IdxT> gendata)
      {
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>      bus(busdata);
        Signals::SignalConnector<DependencyTracking::Variable, IdxT> pmech;
        Signals::SignalConnector<DependencyTracking::Variable, IdxT> omega;
        PhasorDynamics::Genrou<DependencyTracking::Variable, IdxT>   gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<DependencyTracking::Variable, IdxT> gov(makeData());
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        bus.evaluateResidual();
        gen.gather();
        gen.evaluateResidual();
        gov.gather();
        gov.evaluateResidual();

        gov.evaluateJacobian();
        auto* model_jacobian = gov.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Tgov1 DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian(
          PhasorDynamics::BusData<ScalarT, IdxT>    busdata,
          PhasorDynamics::GenrouData<ScalarT, IdxT> gendata)
      {
        PhasorDynamics::Bus<ScalarT, IdxT>      bus(busdata);
        Signals::SignalConnector<ScalarT, IdxT> pmech;
        Signals::SignalConnector<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>   gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(makeData());
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        bus.evaluateResidual();
        gen.gather();
        gen.evaluateResidual();
        gov.gather();
        gov.evaluateResidual();

        gov.setIndices();
        gov.evaluateJacobian();
        gov.constructCsr();
        auto* model_jacobian = gov.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Tgov1 Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif
    }; // class GovernorTgov1Tests

  } // namespace Testing
} // namespace GridKit

#include <iomanip>
#include <iostream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/Tgov1/Tgov1.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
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

    public:
      GovernorTgov1Tests()  = default;
      ~GovernorTgov1Tests() = default;

      TestOutcome genrouDispatchAtValveLimit()
      {
        using namespace PhasorDynamics;
        using namespace PhasorDynamics::Governor;
        using GP           = typename GenrouData<RealT, IdxT>::Parameters;
        using GI           = typename GenrouData<RealT, IdxT>::InitialValues;
        using TP           = typename Tgov1Data<RealT, IdxT>::Parameters;
        TestStatus success = true;

        // ACTIVSg70k generator 845_1: dispatch is exactly at the valve maximum.
        const RealT             vr{-0.531432062311304}, vi{-0.8577067386940612};
        const RealT             p{1.8680000305175781}, q{0.40263137221336365};
        const RealT             v2 = vr * vr + vi * vi;
        GenrouData<RealT, IdxT> data;
        data.initial_values[GI::ir] = (p * vr + q * vi) / v2;
        data.initial_values[GI::ii] = (p * vi - q * vr) / v2;
        data.parameters             = {
            {GP::H, RealT{3.7997589111328125}},
            {GP::D, RealT{0.0}},
            {GP::Ra, RealT{0.0}},
            {GP::Tdop, RealT{6.444900035858154}},
            {GP::Tdopp, RealT{0.044599998742341995}},
            {GP::Tqop, RealT{1.0247999429702759}},
            {GP::Tqopp, RealT{0.07909999787807465}},
            {GP::Xd, RealT{2.164400100708008}},
            {GP::Xdp, RealT{0.3156000077724457}},
            {GP::Xdpp, RealT{0.19990000128746033}},
            {GP::Xq, RealT{2.017899990081787}},
            {GP::Xqp, RealT{0.4607999920845032}},
            {GP::Xqpp, RealT{0.19990000128746033}},
            {GP::Xl, RealT{0.15489999949932098}},
            {GP::S10, RealT{0.14949999749660492}},
            {GP::S12, RealT{0.4968999922275543}},
            {GP::mva, RealT{224.16000366210938}},
        };
        Tgov1Data<RealT, IdxT> limits;
        limits.parameters = {
            {TP::Trate, RealT{224.16000366210938}}, {TP::Pvmax, RealT{0.8333333333333334}}, {TP::Pvmin, RealT{0.16069890327029962}}};
        Bus<ScalarT, IdxT>        bus(vr, vi);
        SignalNode<ScalarT, IdxT> pmech;
        SignalNode<ScalarT, IdxT> omega;
        Genrou<ScalarT, IdxT>     gen(data);
        gen.getBusPorts().template get<GenrouBuses::bus>().connect(&bus);
        gen.getPorts().in.template get<GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<GenrouSignalOutputs::speed>().connect(&omega);
        Tgov1<ScalarT, IdxT> gov(limits);
        gov.getPorts().out.template get<Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<Tgov1SignalInputs::speed>().connect(&omega);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        success       *= bus.allocate() == 0;
        success       *= gen.allocate() == 0;
        success       *= gov.allocate() == 0;
        success       *= bus.initialize() == 0;
        success       *= gen.initialize() == 0;
        success       *= gov.initialize() == 0;
        const auto pv  = static_cast<std::size_t>(Tgov1InternalVariables::PV);
        success       *= isEqual(gov.y().getData()[pv], ScalarT{0.8333333333333334}, RealT{4.0} * std::numeric_limits<RealT>::epsilon());
        return success.report(__func__);
      }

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

        PhasorDynamics::Bus<ScalarT, IdxT>        bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT> pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>     gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        // Test answer keys
        const std::vector<ScalarT> res_answer = {-0.15, -2.0, 0.25};

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gen.allocate();
        gov.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gen.evaluateResidual();
        gov.evaluateResidual();
        bus.evaluateResidual();

        // Set variable values matching the answer key
        auto* y  = gov.y().getData();
        auto* yp = gov.yp().getData();

        y[0] = 0.25; // xturb
        y[1] = 1.0;  // pv
        y[2] = 0.25; // pmech

        // Set derivative values matching the answer key
        yp[0] = 0.25; // xturb_dot
        yp[1] = 2.0;  // pv_dot

        gov.y().setDataUpdated();
        gov.yp().setDataUpdated();
        gov.evaluateResidual();
        auto&       residual      = gov.getResidual();
        const auto* residual_data = residual.getData();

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

        PhasorDynamics::Bus<ScalarT, IdxT>        bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT> pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>     gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gen.evaluateResidual();
        gov.evaluateResidual();
        bus.evaluateResidual();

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
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>        bus(busdata);
        PhasorDynamics::SignalNode<DependencyTracking::Variable, IdxT> pmech;
        PhasorDynamics::SignalNode<DependencyTracking::Variable, IdxT> omega;
        PhasorDynamics::Genrou<DependencyTracking::Variable, IdxT>     gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<DependencyTracking::Variable, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        LinearAlgebra::Vector<DependencyTracking::Variable, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        gen.evaluateResidual();
        gov.evaluateResidual();
        bus.evaluateResidual();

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
        PhasorDynamics::Bus<ScalarT, IdxT>        bus(busdata);
        PhasorDynamics::SignalNode<ScalarT, IdxT> pmech;
        PhasorDynamics::SignalNode<ScalarT, IdxT> omega;
        PhasorDynamics::Genrou<ScalarT, IdxT>     gen(gendata);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        // Create governor to be tested
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> gov(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        gen.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        gen.getPorts().out.template get<PhasorDynamics::GenrouSignalOutputs::speed>().connect(&omega);
        gov.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        gov.getPorts().in.template get<PhasorDynamics::Governor::Tgov1SignalInputs::speed>().connect(&omega);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gov.allocate();
        gen.allocate();

        gen.setVariableIndex(1, gov.size()); // Reset omega index

        bus.initialize();
        gen.initialize();
        gov.initialize();

        gov.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' term

        gen.evaluateResidual();
        gov.evaluateResidual();
        bus.evaluateResidual();

        gov.setSignalIndices();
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

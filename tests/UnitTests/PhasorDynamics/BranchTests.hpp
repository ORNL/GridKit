#include <array>
#include <complex>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class BranchTests
    {
    private:
      using RealT = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

    public:
      BranchTests()  = default;
      ~BranchTests() = default;

      TestOutcome constructor()
      {
        // Verifies Branch construction through the component interface.
        TestStatus success = true;

        auto* bus1 = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.0);
        auto* bus2 = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.1);

        auto* branch = new PhasorDynamics::Branch<ScalarT, IdxT>(PhasorDynamics::BranchData<RealT, IdxT>{});
        branch->getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(bus1);
        branch->getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(bus2);

        success *= (branch != nullptr);

        if (branch)
        {
          delete branch;
        }
        delete bus1;
        delete bus2;

        return success.report(__func__);
      }

      TestOutcome residual()
      {
        // Verifies nominal pi-branch current residual contributions.
        TestStatus success = true;

        RealT R{2.0}; ///< Branch series resistance
        RealT X{4.0}; ///< Branch series reactance
        RealT G{0.2}; ///< Branch shunt conductance
        RealT B{1.2}; ///< Branch shunt charging

        ScalarT Vr1{10.0}; ///< Bus-1 real voltage
        ScalarT Vi1{20.0}; ///< Bus-1 imaginary voltage
        ScalarT Vr2{30.0}; ///< Bus-2 real voltage
        ScalarT Vi2{40.0}; ///< Bus-2 imaginary voltage

        const ScalarT Ir1{17.0};  ///< Solution: real current entering bus-1
        const ScalarT Ii1{-10.0}; ///< Solution: imaginary current entering bus-1
        const ScalarT Ir2{15.0};  ///< Solution: real current entering bus-2
        const ScalarT Ii2{-20.0}; ///< Solution: imaginary current entering bus-2

        PhasorDynamics::Bus<ScalarT, IdxT> bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> bus2(Vr2, Vi2);
        bus1.allocate();
        bus1.initialize();
        bus2.allocate();
        bus2.initialize();

        PhasorDynamics::Branch<ScalarT, IdxT> branch(branchData(R, X, G, B));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.gather();
        // Local evaluation must use the voltages gathered before this change.
        bus1.y().getData()[0]  = 0.0;
        success               *= branch.evaluateResidual() == 0;

        const auto* h  = branch.getCouplingResidual().getData();
        success       *= isEqual(h[0], Ir1);
        success       *= isEqual(h[1], Ii1);
        success       *= isEqual(h[2], Ir2);
        success       *= isEqual(h[3], Ii2);

        bus1.getResidual().setToConst(1.0);
        bus2.getResidual().setToConst(2.0);
        branch.scatter();
        const auto* f1  = bus1.getResidual().getData();
        const auto* f2  = bus2.getResidual().getData();
        success        *= isEqual(f1[0], Ir1 + 1.0);
        success        *= isEqual(f1[1], Ii1 + 1.0);
        success        *= isEqual(f2[0], Ir2 + 2.0);
        success        *= isEqual(f2[1], Ii2 + 2.0);

        success *= branch.setInService(false) == 0;
        branch.gather();
        success *= branch.evaluateResidual() == 0;
        success *= isEqual(h[0], ScalarT{0.0});
        success *= isEqual(h[1], ScalarT{0.0});
        success *= isEqual(h[2], ScalarT{0.0});
        success *= isEqual(h[3], ScalarT{0.0});

        return success.report(__func__);
      }

      TestOutcome terminalTrips()
      {
        using namespace PhasorDynamics;
        using Signal       = Signals::SignalConnector<ScalarT, IdxT>;
        TestStatus success = true;

        Bus<ScalarT, IdxT> bus1(1.0, 0.0);
        Bus<ScalarT, IdxT> bus2(0.6, 0.0);
        bus1.allocate();
        bus2.allocate();
        bus1.initialize();
        bus2.initialize();

        auto data                                       = branchData(2.0, 4.0, 0.2, 0.2);
        data.initial_values[BranchInitialValues::trip2] = 1.0;
        data.monitored_variables.insert(BranchMonitorableVariables::ir1);
        Branch<ScalarT, IdxT> branch(data);
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);

        Signal trip1, trip2;
        branch.getPorts().in[BranchSignalInputs::trip1].connect(&trip1);
        branch.getPorts().in[BranchSignalInputs::trip2].connect(&trip2);
        std::array<Signal, 4> currents;
        for (auto output : Utilities::enum_values<BranchSignalOutputs>())
        {
          branch.getPorts().out[output].connect(&currents[static_cast<size_t>(output)]);
        }
        branch.allocate();
        success *= !branch.verify().passed();

        ScalarT s1 = 0.0, s2 = 0.0;
        IdxT    index = INVALID_INDEX<IdxT>;
        trip1.link(&s1, &index);
        trip2.link(&s2, &index);
        branch.setIndices();

        // Initialization uses the branch operating point, independent of source order.
        success *= branch.initialize() == 0;
        success *= isEqual(currents[0].read(), -0.24, 1e-12);
        success *= isEqual(currents[2].read(), 0.0, 1e-12);

        const auto check = [&](RealT ir1, RealT ii1, RealT ir2, RealT ii2)
        {
          bus1.evaluateResidual();
          bus2.evaluateResidual();
          branch.gather();
          success *= branch.evaluateResidual() == 0;
          branch.scatter();
          success *= isEqual(bus1.Ir(), ir1, 1e-12);
          success *= isEqual(bus1.Ii(), ii1, 1e-12);
          success *= isEqual(bus2.Ir(), ir2, 1e-12);
          success *= isEqual(bus2.Ii(), ii2, 1e-12);
          success *= isEqual(currents[0].read(), bus1.Ir());
          success *= isEqual(currents[1].read(), bus1.Ii());
          success *= isEqual(currents[2].read(), bus2.Ir());
          success *= isEqual(currents[3].read(), bus2.Ii());
        };

        // Either open end leaves an admittance of -0.24 - j0.12 at the connected end.
        check(-0.14, -0.02, -0.02, -0.14);
        s2 = 1.0;

        // A monitor reads live trips without changing the last gathered residual.
        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(branch.getMonitor());
        std::stringstream os;
        monitor.addSink({Model::VariableMonitorFormat::CSV}, os);
        monitor.print();
        const auto values  = Tokenizer<RealT>(os.str(), ',')();
        success           *= values.size() == 2 && isEqual(values[1], -0.24, 1e-12);
        success           *= branch.evaluateResidual() == 0;
        success           *= isEqual(currents[0].read(), -0.14, 1e-12);

        check(-0.24, -0.12, 0.0, 0.0);
        branch.setInService(false);
        check(0.0, 0.0, 0.0, 0.0);
        branch.setInService(true);
        check(-0.24, -0.12, 0.0, 0.0);
        s1 = 1.0;
        check(0.0, 0.0, 0.0, 0.0);
        s2 = 0.0;
        check(0.0, 0.0, -0.144, -0.072);

        // A series-only transformer draws no current with either end open.
        branch.setG(0.0);
        branch.setB(0.0);
        branch.setTap(1.25);
        branch.setPhase(0.3);
        check(0.0, 0.0, 0.0, 0.0);

        return success.report(__func__);
      }

      TestOutcome fixedTrip()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        BusInfinite<ScalarT, IdxT> bus1(1.0, 0.0);
        BusInfinite<ScalarT, IdxT> bus2(0.6, 0.0);
        auto                       data                      = branchData(1.0, 0.0, 0.0, 0.0, 2.0, 0.3);
        data.parameters[BranchParameters::Gmag]              = 0.25;
        data.initial_values[BranchInitialValues::in_service] = false;
        data.initial_values[BranchInitialValues::trip1]      = 1.0;
        Branch<ScalarT, IdxT> branch(data);
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        branch.allocate();
        success       *= branch.initialize() == 0;
        const auto* h  = branch.getCouplingResidual().getData();
        success       *= isEqual(h[2], 0.0);

        // Opening the tapped end retains the magnetizing path seen from bus 2.
        branch.setInService(true);
        branch.gather();
        branch.evaluateResidual();
        success *= isEqual(h[0], 0.0);
        success *= isEqual(h[2], -0.3, 1e-12);
        branch.setTap(1.0);
        branch.evaluateResidual();
        success *= isEqual(h[2], -0.12, 1e-12);

        // The remaining path is the series resistance plus 1/Gmag.
        branch.setR(1e-6);
        branch.evaluateResidual();
        success *= isEqual(h[2], -0.6 / (1e-6 + 4.0), 1e-12);

        return success.report(__func__);
      }

      TestOutcome offNominalResidual()
      {
        // Verifies tap, phase-shift, line-shunt, and bus-1 magnetizing-shunt contributions.
        TestStatus success = true;

        RealT R{2.0};
        RealT X{4.0};
        RealT G{0.4};
        RealT B{0.8};
        RealT Gmag{0.2};
        RealT Bmag{1.2};
        RealT tap{1.25};
        RealT phase{0.3};

        ScalarT Vr1{10.0};
        ScalarT Vi1{20.0};
        ScalarT Vr2{30.0};
        ScalarT Vi2{40.0};

        const ScalarT Ir1{33.679793434963472};
        const ScalarT Ii1{-22.927960563981181};
        const ScalarT Ir2{2.821345956502423};
        const ScalarT Ii2{-19.182080826645358};

        PhasorDynamics::Bus<ScalarT, IdxT> bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> bus2(Vr2, Vi2);
        bus1.allocate();
        bus1.initialize();
        bus2.allocate();
        bus2.initialize();

        using Data         = PhasorDynamics::BranchData<RealT, IdxT>;
        using Parameter    = typename Data::Parameters;
        using InitialValue = typename Data::InitialValues;

        Data data;
        data.parameters[Parameter::R]    = R;
        data.parameters[Parameter::X]    = X;
        data.parameters[Parameter::G]    = G;
        data.parameters[Parameter::B]    = B;
        data.parameters[Parameter::Gmag] = Gmag;
        data.parameters[Parameter::Bmag] = Bmag;

        data.initial_values[InitialValue::tap]   = tap;
        data.initial_values[InitialValue::phase] = phase;

        PhasorDynamics::Branch<ScalarT, IdxT> branch(data);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.gather();
        branch.evaluateResidual();

        const auto* h  = branch.getCouplingResidual().getData();
        success       *= isEqual(h[0], Ir1);
        success       *= isEqual(h[1], Ii1);
        success       *= isEqual(h[2], Ir2);
        success       *= isEqual(h[3], Ii2);

        return success.report(__func__);
      }

      TestOutcome jacobian()
      {
        // Verifies nominal branch residual derivatives.
        TestStatus success = true;

        RealT R{2.0}; ///< Branch series resistance
        RealT X{4.0}; ///< Branch series reactance
        RealT G{0.2}; ///< Branch shunt conductance
        RealT B{1.2}; ///< Branch shunt charging

        DependencyTracking::Variable Vr1{10.0}; ///< Bus-1 real voltage
        DependencyTracking::Variable Vi1{20.0}; ///< Bus-1 imaginary voltage
        DependencyTracking::Variable Vr2{30.0}; ///< Bus-2 real voltage
        DependencyTracking::Variable Vi2{40.0}; ///< Bus-2 imaginary voltage

        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT> bus1(Vr1, Vi1);
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT> bus2(Vr2, Vi2);
        bus1.allocate();
        bus1.initialize();
        bus2.allocate();
        bus2.initialize();
        bus1.y().getData()[0].setVariableNumber(0);
        bus1.y().getData()[1].setVariableNumber(1);
        bus2.y().getData()[0].setVariableNumber(2);
        bus2.y().getData()[1].setVariableNumber(3);

        PhasorDynamics::Branch<DependencyTracking::Variable, IdxT> branch(branchData(R, X, G, B));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.gather();
        branch.evaluateResidual(); ///< Computes the residual and the Jacobian values by tracking
                                   ///< the dependencies

        const auto*                                              residuals = branch.getCouplingResidual().getData();
        std::vector<DependencyTracking::Variable::DependencyMap> ref       = analyticalJacobian(R, X, G, B);

        /// Compare dependencies computed automatically to the ones computed analytically
        for (size_t i = 0; i < ref.size(); ++i)
        {
          DependencyTracking::Variable                       res           = residuals[i];
          const DependencyTracking::Variable::DependencyMap& dependencies  = res.getDependencies();
          success                                                         *= (GridKit::Testing::isEqual(dependencies, ref[i]));
        }

        // A trip at terminal 1 scales its own closed current by below(s1, 0.5).
        DependencyTracking::Variable                                 s1{0.5, 4};
        IdxT                                                         index = 4;
        Signals::SignalConnector<DependencyTracking::Variable, IdxT> trip1;
        trip1.link(&s1, &index);
        branch.getPorts().in[PhasorDynamics::BranchSignalInputs::trip1].connect(&trip1);
        branch.allocate();
        branch.gather();
        branch.evaluateResidual();
        const auto* h  = branch.getCouplingResidual().getData();
        success       *= isEqual(h[0].der(index), -17.0 * Math::MU<RealT> / 4.0, 1e-12);
        success       *= isEqual(h[1].der(index), 10.0 * Math::MU<RealT> / 4.0, 1e-12);

        return success.report(__func__);
      }

      TestOutcome offNominalJacobian()
      {
        TestStatus success = true;

        RealT R{2.0};
        RealT X{4.0};
        RealT G{0.2};
        RealT B{1.2};
        RealT tap{1.25};
        RealT phase{0.3};

        DependencyTracking::Variable Vr1{10.0};
        DependencyTracking::Variable Vi1{20.0};
        DependencyTracking::Variable Vr2{30.0};
        DependencyTracking::Variable Vi2{40.0};

        Vr1.setVariableNumber(0);
        Vi1.setVariableNumber(1);
        Vr2.setVariableNumber(2);
        Vi2.setVariableNumber(3);

        PhasorDynamics::BusInfinite<DependencyTracking::Variable, IdxT> bus1(Vr1, Vi1);
        PhasorDynamics::BusInfinite<DependencyTracking::Variable, IdxT> bus2(Vr2, Vi2);

        PhasorDynamics::Branch<DependencyTracking::Variable, IdxT> branch(branchData(R, X, G, B, tap, phase));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.gather();
        branch.evaluateResidual();

        const auto*                                              residuals = branch.getCouplingResidual().getData();
        std::vector<DependencyTracking::Variable::DependencyMap> ref       = analyticalJacobian(R, X, G, B, tap, phase);

        for (size_t i = 0; i < ref.size(); ++i)
        {
          DependencyTracking::Variable                       res           = residuals[i];
          const DependencyTracking::Variable::DependencyMap& dependencies  = res.getDependencies();
          success                                                         *= (GridKit::Testing::isEqual(dependencies, ref[i]));
        }

        return success.report(__func__);
      }

#ifdef GRIDKIT_ENABLE_ENZYME
      TestOutcome tripJacobian()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        BusInfinite<ScalarT, IdxT> bus1(1.0, 0.0);
        Bus<ScalarT, IdxT>         bus2(0.6, 0.0);
        bus2.allocate();
        bus2.initialize();
        for (IdxT i = 0; i < 2; ++i)
        {
          bus2.setVariableIndex(i, i);
          bus2.setResidualIndex(i, i);
        }

        ScalarT                                 s2    = 0.0;
        IdxT                                    index = 2;
        Signals::SignalConnector<ScalarT, IdxT> trip;
        trip.link(&s2, &index);
        Branch<ScalarT, IdxT> branch(branchData(0.0, 0.1, 0.0, 0.0));
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        branch.getPorts().in[BranchSignalInputs::trip2].connect(&trip);
        branch.allocate();
        branch.setIndices();
        success        *= branch.evaluateJacobian() == 0;
        const auto nnz  = branch.nnz();

        // At half trip, dIi2/ds2 = (-4)(-mu/4).
        s2                                                    = 0.5;
        success                                              *= branch.evaluateJacobian() == 0;
        success                                              *= branch.nnz() == nnz;
        auto*                                       jacobian  = branch.getCooJacobian();
        DependencyTracking::Variable::DependencyMap row;
        for (IdxT k = 0; k < jacobian->getNnz(); ++k)
        {
          if (jacobian->getRowData()[k] == bus2.getResidualIndex(1))
          {
            row[jacobian->getColData()[k]] += jacobian->getValues()[k];
          }
        }
        success *= isEqual(row[bus2.getVariableIndex(0)], 5.0, 1e-12);
        success *= isEqual(row[index], Math::MU<RealT>, 1e-12);
        return success.report(__func__);
      }

      TestOutcome outOfServiceJacobian()
      {
        // Verify zero currents, fixed sparsity, and restoration after switching.
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT> bus1(10.0, 20.0);
        PhasorDynamics::Bus<ScalarT, IdxT> bus2(30.0, 40.0);
        bus1.allocate();
        bus2.allocate();
        bus1.initialize();
        bus2.initialize();
        for (IdxT i = 0; i < 2; ++i)
        {
          bus1.setVariableIndex(i, i);
          bus1.setResidualIndex(i, i);
          bus2.setVariableIndex(i, i + 2);
          bus2.setResidualIndex(i, i + 2);
        }

        PhasorDynamics::Branch<ScalarT, IdxT> branch(branchData(2.0, 4.0, 0.2, 1.2, 1.25, 0.3));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.setIndices();
        branch.gather();
        branch.evaluateResidual();
        branch.evaluateJacobian();
        const IdxT nnz                     = branch.nnz();
        success                           *= nnz == 16;
        auto*                    jacobian  = branch.getCooJacobian();
        const std::vector<IdxT>  rows(jacobian->getRowData(), jacobian->getRowData() + nnz);
        const std::vector<IdxT>  cols(jacobian->getColData(), jacobian->getColData() + nnz);
        const std::vector<RealT> values(jacobian->getValues(), jacobian->getValues() + nnz);

        const auto ref = analyticalJacobian(2.0, 4.0, 0.2, 1.2, 1.25, 0.3);
        for (size_t i = 0; i < values.size(); ++i)
        {
          success *= isEqual(values[i], ref.at(static_cast<size_t>(rows[i])).at(static_cast<size_t>(cols[i])));
        }

        success *= branch.setInService(false) == 0;
        branch.gather();
        branch.evaluateResidual();
        const auto* h  = branch.getCouplingResidual().getData();
        success       *= isEqual(h[0], ScalarT{0.0});
        success       *= isEqual(h[1], ScalarT{0.0});
        success       *= isEqual(h[2], ScalarT{0.0});
        success       *= isEqual(h[3], ScalarT{0.0});
        branch.evaluateJacobian();
        success *= branch.nnz() == nnz;

        jacobian = branch.getCooJacobian();
        for (IdxT i = 0; i < nnz; ++i)
        {
          success *= jacobian->getRowData()[i] == rows[i];
          success *= jacobian->getColData()[i] == cols[i];
          success *= isEqual(jacobian->getValues()[i], RealT{0.0});
        }

        success *= branch.setInService(true) == 0;
        branch.evaluateJacobian();
        success  *= branch.nnz() == nnz;
        jacobian  = branch.getCooJacobian();
        for (IdxT i = 0; i < nnz; ++i)
        {
          success *= jacobian->getRowData()[i] == rows[i];
          success *= jacobian->getColData()[i] == cols[i];
          success *= isEqual(jacobian->getValues()[i], values[i]);
        }

        return success.report(__func__);
      }
#endif

      TestOutcome parameterSetters()
      {
        // Verifies parameter setters refresh derived admittance values.
        TestStatus success = true;

        const RealT R{2.0};
        const RealT X{4.0};
        const RealT G{0.2};
        const RealT B{1.2};
        const RealT tap{1.25};
        const RealT phase{0.3};

        const ScalarT Vr1{10.0};
        const ScalarT Vi1{20.0};
        const ScalarT Vr2{30.0};
        const ScalarT Vi2{40.0};

        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus2(Vr2, Vi2);
        ref_bus1.allocate();
        ref_bus1.initialize();
        ref_bus2.allocate();
        ref_bus2.initialize();
        PhasorDynamics::Branch<ScalarT, IdxT> ref_branch(branchData(R, X, G, B, tap, phase));
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&ref_bus1);
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&ref_bus2);

        PhasorDynamics::Bus<ScalarT, IdxT> test_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> test_bus2(Vr2, Vi2);
        test_bus1.allocate();
        test_bus1.initialize();
        test_bus2.allocate();
        test_bus2.initialize();
        PhasorDynamics::Branch<ScalarT, IdxT> test_branch(branchData(1.0, 1.0, 0.0, 0.0));
        test_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&test_bus1);
        test_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&test_bus2);

        test_branch.setR(R);
        test_branch.setX(X);
        test_branch.setG(G);
        test_branch.setB(B);
        test_branch.setTap(tap);
        test_branch.setPhase(phase);

        success *= ref_branch.allocate() == 0;
        success *= test_branch.allocate() == 0;
        ref_branch.gather();
        success *= ref_branch.evaluateResidual() == 0;
        test_branch.gather();
        success *= test_branch.evaluateResidual() == 0;

        const auto* reference = ref_branch.getCouplingResidual().getData();
        const auto* actual    = test_branch.getCouplingResidual().getData();
        for (IdxT i = 0; i < 4; ++i)
        {
          success *= isEqual(actual[i], reference[i]);
        }

        return success.report(__func__);
      }

      TestOutcome parameterValidation()
      {
        // Verifies invalid branch parameters are rejected.
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT> bus1(1.0, 0.0);
        PhasorDynamics::Bus<ScalarT, IdxT> bus2(1.0, 0.0);

        PhasorDynamics::Branch<ScalarT, IdxT> valid_branch(branchData(0.0, 0.1, 0.0, 0.0));
        valid_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        const auto missing_terminal  = valid_branch.verify();
        success                     *= missing_terminal.errors().size() == 1
                   && missing_terminal.errors().front().find("bus2") != std::string::npos;
        valid_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        success *= (valid_branch.verify().passed());

        // A zero diagonal is singular only when that terminal can open.
        auto data                                                       = branchData(1.0, 0.0, -2.0, 0.0, 2.0);
        data.initial_values[PhasorDynamics::BranchInitialValues::trip2] = 1.0;
        PhasorDynamics::Branch<ScalarT, IdxT> singular(data);
        singular.getBusPorts()[PhasorDynamics::BranchBuses::bus1].connect(&bus1);
        singular.getBusPorts()[PhasorDynamics::BranchBuses::bus2].connect(&bus2);
        success *= !singular.verify().passed();

        const auto previous_verbosity = Log::verbosity();
        // Suppress expected errors from the invalid branch configurations below.
        // Use EVERYTHING to inspect those diagnostics.
        Log::setVerbosity(Log::Verbosity::NONE);

        PhasorDynamics::Branch<ScalarT, IdxT> zero_impedance_branch(branchData(0.0, 0.0, 0.0, 0.0));
        zero_impedance_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        zero_impedance_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        success *= (!zero_impedance_branch.verify().passed());

        PhasorDynamics::Branch<ScalarT, IdxT> zero_tap_branch(branchData(0.0, 0.1, 0.0, 0.0, 0.0, 0.0));
        zero_tap_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        zero_tap_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        success *= (!zero_tap_branch.verify().passed());

        PhasorDynamics::Branch<ScalarT, IdxT> negative_tap_branch(branchData(0.0, 0.1, 0.0, 0.0, -1.0, 0.0));
        negative_tap_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        negative_tap_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        success *= (!negative_tap_branch.verify().passed());

        const RealT nan = std::numeric_limits<RealT>::quiet_NaN();

        success *= configurationRejected(
            [&]()
            {
              PhasorDynamics::Branch<ScalarT, IdxT> nonfinite_branch(branchData(nan, 0.1, 0.0, 0.0));
              nonfinite_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
              nonfinite_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
              return nonfinite_branch.verify();
            });

        Log::setVerbosity(previous_verbosity);
        return success.report(__func__);
      }

      TestOutcome dataConstructorDefaults()
      {
        // Verifies omitted data parameters use tap and phase defaults.
        TestStatus success = true;

        const RealT R{2.0};
        const RealT X{4.0};
        const RealT G{0.2};
        const RealT B{1.2};

        const ScalarT Vr1{10.0};
        const ScalarT Vi1{20.0};
        const ScalarT Vr2{30.0};
        const ScalarT Vi2{40.0};

        using Data      = PhasorDynamics::BranchData<RealT, IdxT>;
        using Parameter = typename Data::Parameters;
        using Buses     = typename Data::Buses;

        Data data;
        data.buses[Buses::bus1]       = 1;
        data.buses[Buses::bus2]       = 2;
        data.parameters[Parameter::R] = R;
        data.parameters[Parameter::X] = X;
        data.parameters[Parameter::G] = G;
        data.parameters[Parameter::B] = B;

        PhasorDynamics::Bus<ScalarT, IdxT> data_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> data_bus2(Vr2, Vi2);
        data_bus1.allocate();
        data_bus1.initialize();
        data_bus2.allocate();
        data_bus2.initialize();

        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus2(Vr2, Vi2);
        ref_bus1.allocate();
        ref_bus1.initialize();
        ref_bus2.allocate();
        ref_bus2.initialize();

        PhasorDynamics::Branch<ScalarT, IdxT> data_branch(data);
        data_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&data_bus1);
        data_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&data_bus2);
        PhasorDynamics::Branch<ScalarT, IdxT> ref_branch(branchData(R, X, G, B, 1.0, 0.0));
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&ref_bus1);
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&ref_bus2);

        success *= ref_branch.allocate() == 0;
        success *= data_branch.allocate() == 0;
        ref_branch.gather();
        success *= ref_branch.evaluateResidual() == 0;
        data_branch.gather();
        success *= data_branch.evaluateResidual() == 0;

        const auto* reference = ref_branch.getCouplingResidual().getData();
        const auto* actual    = data_branch.getCouplingResidual().getData();
        for (IdxT i = 0; i < 4; ++i)
        {
          success *= isEqual(actual[i], reference[i]);
        }

        return success.report(__func__);
      }

    private:
      static PhasorDynamics::BranchData<RealT, IdxT> branchData(const RealT R,
                                                                const RealT X,
                                                                const RealT G,
                                                                const RealT B,
                                                                const RealT tap   = 1.0,
                                                                const RealT phase = 0.0)
      {
        using Parameter    = PhasorDynamics::BranchParameters;
        using InitialValue = PhasorDynamics::BranchInitialValues;

        PhasorDynamics::BranchData<RealT, IdxT> data;
        data.parameters[Parameter::R] = R;
        data.parameters[Parameter::X] = X;
        data.parameters[Parameter::G] = G;
        data.parameters[Parameter::B] = B;

        data.initial_values[InitialValue::tap]   = tap;
        data.initial_values[InitialValue::phase] = phase;
        return data;
      }

      std::vector<DependencyTracking::Variable::DependencyMap> analyticalJacobian(const RealT R,
                                                                                  const RealT X,
                                                                                  const RealT G,
                                                                                  const RealT B,
                                                                                  const RealT tap   = 1.0,
                                                                                  const RealT phase = 0.0)
      {
        const RealT denom   = R * R + X * X;
        const RealT g       = R / denom;
        const RealT b       = -X / denom;
        const RealT inv_tap = RealT{1.0} / tap;

        const std::complex<RealT> ybr{g, b};
        const std::complex<RealT> ysh{G, B};
        const std::complex<RealT> rotation{std::cos(phase), std::sin(phase)};
        const std::complex<RealT> ydiag = -ybr;

        const std::complex<RealT> y11 = ydiag * inv_tap * inv_tap - RealT{0.5} * ysh;
        const std::complex<RealT> y12 = ybr * rotation * inv_tap;
        const std::complex<RealT> y21 = ybr * std::conj(rotation) * inv_tap;
        const std::complex<RealT> y22 = ydiag - RealT{0.5} * ysh;

        std::vector<DependencyTracking::Variable::DependencyMap> dependencies(4);
        dependencies[0] = {{0, y11.real()}, {1, -y11.imag()}, {2, y12.real()}, {3, -y12.imag()}};
        dependencies[1] = {{0, y11.imag()}, {1, y11.real()}, {2, y12.imag()}, {3, y12.real()}};
        dependencies[2] = {{0, y21.real()}, {1, -y21.imag()}, {2, y22.real()}, {3, -y22.imag()}};
        dependencies[3] = {{0, y21.imag()}, {1, y21.real()}, {2, y22.imag()}, {3, y22.real()}};

        return dependencies;
      }
    }; // class BranchTest

  } // namespace Testing
} // namespace GridKit

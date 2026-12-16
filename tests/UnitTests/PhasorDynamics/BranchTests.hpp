#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/Branch.hpp>
#include <GridKit/Model/PhasorDynamics/Branch/BranchData.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusSignalVoltageIn/BusSignalVoltageIn.hpp>
#include <GridKit/Model/PhasorDynamics/SignalIn.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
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
        bus1.evaluateResidual();
        bus2.allocate();
        bus2.initialize();
        bus2.evaluateResidual();

        PhasorDynamics::Branch<ScalarT, IdxT> branch(branchData(R, X, G, B));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.evaluateResidual();

        success *= isEqual(bus1.Ir(), Ir1);
        success *= isEqual(bus1.Ii(), Ii1);
        success *= isEqual(bus2.Ir(), Ir2);
        success *= isEqual(bus2.Ii(), Ii2);

        return success.report(__func__);
      }

      TestOutcome terminalTrips()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        Bus<ScalarT, IdxT> bus1(1.0, 0.0);
        Bus<ScalarT, IdxT> bus2(0.6, 0.0);
        bus1.allocate();
        bus2.allocate();
        bus1.initialize();
        bus2.initialize();

        Branch<ScalarT, IdxT> branch(branchData(2.0, 4.0, 0.2, 0.2));
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        SignalNode<ScalarT, IdxT> trip1, trip2;
        branch.getPorts().in[BranchSignalInputs::trip1].connect(&trip1);
        branch.getPorts().in[BranchSignalInputs::trip2].connect(&trip2);
        branch.allocate();
        success *= !branch.verify().passed();

        ScalarT s1 = 0.0, s2 = 0.0;
        IdxT    index = INVALID_INDEX<IdxT>;
        trip1.link(&s1, &index);
        trip2.link(&s2, &index);
        success *= branch.verify().passed();

        const auto check = [&](RealT ir1, RealT ii1, RealT ir2, RealT ii2)
        {
          bus1.evaluateResidual();
          bus2.evaluateResidual();
          branch.evaluateResidual();
          success *= isEqual(bus1.Ir(), ir1, 1e-12);
          success *= isEqual(bus1.Ii(), ii1, 1e-12);
          success *= isEqual(bus2.Ir(), ir2, 1e-12);
          success *= isEqual(bus2.Ii(), ii2, 1e-12);
        };

        // Either open end leaves an admittance of -0.24 - j0.12 at the closed end.
        check(-0.14, -0.02, -0.02, -0.14);
        s2 = 1.0;
        check(-0.24, -0.12, 0.0, 0.0);
        branch.setInService(false);
        check(0.0, 0.0, 0.0, 0.0);
        branch.setInService(true);
        s1 = 1.0;
        check(0.0, 0.0, 0.0, 0.0);
        s2 = 0.0;
        check(0.0, 0.0, -0.144, -0.072);

        branch.setR(0.0);
        branch.setX(0.125);
        branch.setG(0.0);
        branch.setB(16.0);
        success *= !branch.verify().passed();
        return success.report(__func__);
      }

      TestOutcome currentOutputs()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        BusInfinite<ScalarT, IdxT> bus1(1.0, 0.0);
        Bus<ScalarT, IdxT>         bus2(0.6, 0.0);
        bus1.allocate();
        bus2.allocate();
        bus1.initialize();
        bus2.initialize();

        SignalNodeSet<ScalarT, IdxT> nodes;
        nodes.add({.name = "ii1", .signal_id = 1});
        nodes.add({.name = "trip2", .signal_id = 2});
        ScalarT s2    = 0.0;
        IdxT    index = 2;
        nodes[2]->link(&s2, &index);

        auto data                                     = branchData(0.0, 0.1, 0.0, 0.0);
        data.signal_outputs[BranchSignalOutputs::ii1] = 1;
        data.signal_inputs[BranchSignalInputs::trip2] = 2;
        Branch<ScalarT, IdxT> branch(data);
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        branch.getPorts().connect(data, nodes);
        SignalIn<ScalarT, IdxT> ii1;
        ii1.allowComputed();
        ii1.connect(nodes[1]);
        branch.allocate();
        success *= branch.verify().passed();
        success *= branch.size() == 0;
        success *= isEqual(ii1.readSignal(), 4.0, 1e-12);

        success *= branch.getPorts().maxInputNnz() == 1;
#ifdef GRIDKIT_ENABLE_ENZYME
        std::vector<IdxT>  cols(ii1.maxNnz());
        std::vector<RealT> vals(ii1.maxNnz());
        success                 *= ii1.evaluateJacobian(cols.data(), vals.data()) == 3;
        const auto initial_cols  = cols;
#endif

        // No residual evaluation is needed between reads.
        s2       = 0.5;
        success *= isEqual(ii1.readSignal(), 2.0, 1e-12);
#ifdef GRIDKIT_ENABLE_ENZYME
        const auto nnz  = ii1.evaluateJacobian(cols.data(), vals.data());
        success        *= nnz == 3 && cols == initial_cols;
        DependencyTracking::Variable::DependencyMap gradient;
        for (size_t k = 0; k < static_cast<size_t>(nnz); ++k)
        {
          gradient[cols[k]] += vals[k];
        }
        success *= isEqual(gradient, {{0, -5.0}, {1, 0.0}, {index, -Math::MU<RealT>}}, 1e-12);
#endif
        bus2.Vr()  = 0.8;
        success   *= isEqual(ii1.readSignal(), 1.0, 1e-12);
        branch.setInService(false);
        success *= isEqual(ii1.readSignal(), 0.0, 1e-12);
#ifdef GRIDKIT_ENABLE_ENZYME
        success *= ii1.evaluateJacobian(cols.data(), vals.data()) == nnz;
        success *= cols == initial_cols;
        for (size_t k = 0; k < static_cast<size_t>(nnz); ++k)
        {
          success *= isEqual(vals[k], 0.0, 1e-12);
        }
#endif

        const auto& trip2 = branch.getPorts().in[BranchSignalInputs::trip2];
        IdxT        column;
        RealT       value;
        success *= trip2.maxNnz() == 1;
        success *= trip2.evaluateJacobian(&column, &value) == 1;
        success *= column == index && value == 1.0;
        index    = INVALID_INDEX<IdxT>;
        success *= branch.getPorts().maxInputNnz() == 0;
        success *= trip2.evaluateJacobian(&column, &value) == 0;

        // A trip input needs a single source variable.
        try
        {
          branch.getPorts().in[BranchSignalInputs::trip1].connect(nodes[1]);
          success = false;
        }
        catch (const std::runtime_error&)
        {
          success *= !branch.getPorts().in[BranchSignalInputs::trip1].connected();
        }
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
        bus1.evaluateResidual();
        bus2.allocate();
        bus2.initialize();
        bus2.evaluateResidual();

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
        using Output = typename Data::SignalOutputs;
        PhasorDynamics::SignalNode<ScalarT, IdxT> ir1, ii1, ir2, ii2;
        branch.getPorts().out[Output::ir1].connect(&ir1);
        branch.getPorts().out[Output::ii1].connect(&ii1);
        branch.getPorts().out[Output::ir2].connect(&ir2);
        branch.getPorts().out[Output::ii2].connect(&ii2);
        branch.allocate();
        success *= isEqual(ir1.read(), Ir1);
        success *= isEqual(ii1.read(), Ii1);
        success *= isEqual(ir2.read(), Ir2);
        success *= isEqual(ii2.read(), Ii2);

        branch.evaluateResidual();

        success *= isEqual(bus1.Ir(), Ir1);
        success *= isEqual(bus1.Ii(), Ii1);
        success *= isEqual(bus2.Ir(), Ir2);
        success *= isEqual(bus2.Ii(), Ii2);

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
        bus1.evaluateResidual();
        bus2.allocate();
        bus2.initialize();
        bus2.evaluateResidual();
        bus1.Vr().setVariableNumber(0);
        bus1.Vi().setVariableNumber(1);
        bus2.Vr().setVariableNumber(2);
        bus2.Vi().setVariableNumber(3);

        PhasorDynamics::Branch<DependencyTracking::Variable, IdxT> branch(branchData(R, X, G, B));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.evaluateResidual(); ///< Computes the residual and the Jacobian values by tracking
                                   ///< the dependencies

        std::vector<DependencyTracking::Variable>                residuals{bus1.Ir(), bus1.Ii(), bus2.Ir(), bus2.Ii()};
        std::vector<DependencyTracking::Variable::DependencyMap> ref = analyticalJacobian(R, X, G, B);

        /// Compare dependencies computed automatically to the ones computed analytically
        for (size_t i = 0; i < residuals.size(); ++i)
        {
          DependencyTracking::Variable                       res           = residuals[i];
          const DependencyTracking::Variable::DependencyMap& dependencies  = res.getDependencies();
          success                                                         *= (GridKit::Testing::isEqual(dependencies, ref[i]));
        }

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
        branch.evaluateResidual();

        std::vector<DependencyTracking::Variable>                residuals{bus1.Ir(), bus1.Ii(), bus2.Ir(), bus2.Ii()};
        std::vector<DependencyTracking::Variable::DependencyMap> ref = analyticalJacobian(R, X, G, B, tap, phase);

        for (size_t i = 0; i < residuals.size(); ++i)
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
        bus1.allocate();
        bus2.allocate();
        bus1.initialize();
        bus2.initialize();

        ScalarT                   s2    = 0.0;
        IdxT                      index = 2;
        SignalNode<ScalarT, IdxT> trip;
        trip.link(&s2, &index);
        Branch<ScalarT, IdxT> branch(branchData(0.0, 0.1, 0.0, 0.0));
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        branch.getPorts().in[BranchSignalInputs::trip2].connect(&trip);
        branch.allocate();
        branch.evaluateJacobian();
        const auto nnz = branch.nnz();

        // At half trip, dIi2/ds2 = (-4)(-mu/4).
        s2 = 0.5;
        branch.evaluateJacobian();
        success *= branch.nnz() == nnz;

        auto*                                       jacobian = branch.getCooJacobian();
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

      TestOutcome signalVoltageJacobian()
      {
        using namespace PhasorDynamics;
        TestStatus success = true;

        // Bus 1 has no equations. Its voltage source owns columns 0 and 1.
        ScalarT                   vr = 1.0, vi = 0.0;
        IdxT                      vr_index = 0, vi_index = 1;
        SignalNode<ScalarT, IdxT> vr_node, vi_node;
        vr_node.link(&vr, &vr_index);
        vi_node.link(&vi, &vi_index);
        BusSignalVoltageIn<ScalarT, IdxT> bus1;
        bus1.getPorts().in[BusSignalInputs::vr].connect(&vr_node);
        bus1.getPorts().in[BusSignalInputs::vi].connect(&vi_node);
        Bus<ScalarT, IdxT> bus2(0.6, 0.0);
        bus1.allocate();
        bus2.allocate();
        bus2.setVariableIndex(0, 2);
        bus2.setVariableIndex(1, 3);
        bus1.initialize();
        bus2.initialize();

        Branch<ScalarT, IdxT> branch(branchData(2.0, 4.0, 0.2, 1.2));
        branch.getBusPorts()[BranchBuses::bus1].connect(&bus1);
        branch.getBusPorts()[BranchBuses::bus2].connect(&bus2);
        branch.allocate();
        branch.evaluateJacobian();

        auto*                                                       jacobian = branch.getCooJacobian();
        std::map<IdxT, DependencyTracking::Variable::DependencyMap> rows;
        for (IdxT k = 0; k < jacobian->getNnz(); ++k)
        {
          rows[jacobian->getRowData()[k]][jacobian->getColData()[k]] += jacobian->getValues()[k];
        }
        const auto ref  = analyticalJacobian(2.0, 4.0, 0.2, 1.2);
        success        *= rows.size() == 2;
        success        *= isEqual(rows[0], ref[2]);
        success        *= isEqual(rows[1], ref[3]);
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

        PhasorDynamics::Branch<ScalarT, IdxT> branch(branchData(2.0, 4.0, 0.2, 1.2));
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        branch.allocate();
        branch.evaluateJacobian();
        const IdxT nnz                     = branch.nnz();
        success                           *= nnz > 0;
        auto*                    jacobian  = branch.getCooJacobian();
        const std::vector<IdxT>  rows(jacobian->getRowData(), jacobian->getRowData() + nnz);
        const std::vector<IdxT>  cols(jacobian->getColData(), jacobian->getColData() + nnz);
        const std::vector<RealT> values(jacobian->getValues(), jacobian->getValues() + nnz);

        success *= branch.setInService(false) == 0;
        bus1.evaluateResidual();
        bus2.evaluateResidual();
        branch.evaluateResidual();
        success *= isEqual(bus1.Ir(), ScalarT{0.0});
        success *= isEqual(bus1.Ii(), ScalarT{0.0});
        success *= isEqual(bus2.Ir(), ScalarT{0.0});
        success *= isEqual(bus2.Ii(), ScalarT{0.0});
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
        ref_bus1.evaluateResidual();
        ref_bus2.allocate();
        ref_bus2.initialize();
        ref_bus2.evaluateResidual();
        PhasorDynamics::Branch<ScalarT, IdxT> ref_branch(branchData(R, X, G, B, tap, phase));
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&ref_bus1);
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&ref_bus2);

        PhasorDynamics::Bus<ScalarT, IdxT> test_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> test_bus2(Vr2, Vi2);
        test_bus1.allocate();
        test_bus1.initialize();
        test_bus1.evaluateResidual();
        test_bus2.allocate();
        test_bus2.initialize();
        test_bus2.evaluateResidual();
        PhasorDynamics::Branch<ScalarT, IdxT> test_branch(branchData(1.0, 1.0, 0.0, 0.0));
        test_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&test_bus1);
        test_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&test_bus2);

        test_branch.setR(R);
        test_branch.setX(X);
        test_branch.setG(G);
        test_branch.setB(B);
        test_branch.setTap(tap);
        test_branch.setPhase(phase);

        ref_branch.evaluateResidual();
        test_branch.evaluateResidual();

        success *= isEqual(test_bus1.Ir(), ref_bus1.Ir());
        success *= isEqual(test_bus1.Ii(), ref_bus1.Ii());
        success *= isEqual(test_bus2.Ir(), ref_bus2.Ir());
        success *= isEqual(test_bus2.Ii(), ref_bus2.Ii());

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
        data_bus1.evaluateResidual();
        data_bus2.allocate();
        data_bus2.initialize();
        data_bus2.evaluateResidual();

        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus1(Vr1, Vi1);
        PhasorDynamics::Bus<ScalarT, IdxT> ref_bus2(Vr2, Vi2);
        ref_bus1.allocate();
        ref_bus1.initialize();
        ref_bus1.evaluateResidual();
        ref_bus2.allocate();
        ref_bus2.initialize();
        ref_bus2.evaluateResidual();

        PhasorDynamics::Branch<ScalarT, IdxT> data_branch(data);
        data_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&data_bus1);
        data_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&data_bus2);
        PhasorDynamics::Branch<ScalarT, IdxT> ref_branch(branchData(R, X, G, B, 1.0, 0.0));
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&ref_bus1);
        ref_branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&ref_bus2);

        data_branch.evaluateResidual();
        ref_branch.evaluateResidual();

        success *= isEqual(data_bus1.Ir(), ref_bus1.Ir());
        success *= isEqual(data_bus1.Ii(), ref_bus1.Ii());
        success *= isEqual(data_bus2.Ir(), ref_bus2.Ir());
        success *= isEqual(data_bus2.Ii(), ref_bus2.Ii());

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
        // Form the reference admittances in polar coordinates.
        const RealT y     = ONE<RealT> / std::hypot(R, X);
        const RealT angle = std::atan2(-X, R);
        const RealT g11   = -y * std::cos(angle) / (tap * tap) - HALF<RealT> * G;
        const RealT b11   = -y * std::sin(angle) / (tap * tap) - HALF<RealT> * B;
        const RealT g12   = y * std::cos(angle + phase) / tap;
        const RealT b12   = y * std::sin(angle + phase) / tap;
        const RealT g21   = y * std::cos(angle - phase) / tap;
        const RealT b21   = y * std::sin(angle - phase) / tap;
        const RealT g22   = -y * std::cos(angle) - HALF<RealT> * G;
        const RealT b22   = -y * std::sin(angle) - HALF<RealT> * B;

        return {
            {{0, g11}, {1, -b11}, {2, g12}, {3, -b12}},
            {{0, b11}, {1, g11}, {2, b12}, {3, g12}},
            {{0, g21}, {1, -b21}, {2, g22}, {3, -b22}},
            {{0, b21}, {1, g21}, {2, b22}, {3, g22}},
        };
      }
    }; // class BranchTest

  } // namespace Testing
} // namespace GridKit

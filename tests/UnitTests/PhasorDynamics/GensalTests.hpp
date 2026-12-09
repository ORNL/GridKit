#include <algorithm>
#include <iostream>
#include <sstream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class ScalarT, typename IdxT>
    class GensalTests
    {
    private:
      using RealT                   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using GensalDataT             = PhasorDynamics::GensalData<RealT, IdxT>;
      static constexpr ScalarT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

      static GensalDataT makeGensalData()
      {
        using Parameter    = typename GensalDataT::Parameters;
        using InitialValue = typename GensalDataT::InitialValues;
        using Buses        = typename GensalDataT::Buses;

        GensalDataT data;
        data.device_class                 = "Gensal";
        data.disambiguation_string        = "1";
        data.buses[Buses::bus]            = 1;
        data.parameters[Parameter::H]     = RealT{3.0};
        data.parameters[Parameter::D]     = RealT{0.0};
        data.parameters[Parameter::Ra]    = RealT{0.0};
        data.parameters[Parameter::Tdop]  = RealT{7.0};
        data.parameters[Parameter::Tdopp] = RealT{0.04};
        data.parameters[Parameter::Tqopp] = RealT{0.05};
        data.parameters[Parameter::Xd]    = RealT{2.1};
        data.parameters[Parameter::Xdp]   = RealT{0.2};
        data.parameters[Parameter::Xdpp]  = RealT{0.18};
        data.parameters[Parameter::Xq]    = RealT{0.5};
        data.parameters[Parameter::Xl]    = RealT{0.15};
        data.parameters[Parameter::S10]   = RealT{0.0};
        data.parameters[Parameter::S12]   = RealT{0.0};

        // Terminal current of 1 + j0.05013 p.u. at a 1 + j0 bus
        data.initial_values[InitialValue::ir] = RealT{1.0};
        data.initial_values[InitialValue::ii] = RealT{-0.05013};

        return data;
      }

      /// Rows 3 and 4 divide state rounding by Tdopp or Tqopp; the measured worst row is 12 eps.
      static ScalarT steadyStateTolerance(const GensalDataT& data)
      {
        using Parameter = typename GensalDataT::Parameters;

        const RealT Tdopp = std::get<RealT>(data.parameters.at(Parameter::Tdopp));
        const RealT Tqopp = std::get<RealT>(data.parameters.at(Parameter::Tqopp));
        return std::numeric_limits<RealT>::epsilon() / std::min(Tdopp, Tqopp);
      }

    public:
      GensalTests()  = default;
      ~GensalTests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        auto* bus  = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.0);
        auto  data = makeGensalData();

        auto* machine = new PhasorDynamics::Gensal<ScalarT, IdxT>(data);
        machine->getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(bus);

        success *= (machine != nullptr);

        if (machine)
        {
          // Five differential states; algebraic quantities are evaluated inline.
          success *= (machine->size() == IdxT{5});
          delete machine;
        }
        delete bus;

        return success.report(__func__);
      }

      /**
       * @brief Checks residual evaluation at initialized steady state.
       */
      TestOutcome residual()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.0, 0.0);
        auto                                  data = makeGensalData();
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        bus.initialize();

        gen.allocate();
        gen.initialize();
        gen.evaluateResidual();

        const auto& f      = gen.getResidual();
        const auto* f_data = f.getData();
        const auto  tol    = steadyStateTolerance(data);
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol))
          {
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks initialized steady state with nonzero armature resistance.
       */
      TestOutcome residual_nonzero_ra()
      {
        TestStatus success = true;

        using Parameter    = typename GensalDataT::Parameters;
        using InitialValue = typename GensalDataT::InitialValues;

        auto data                       = makeGensalData();
        data.parameters[Parameter::Ra]  = RealT{0.05};
        data.parameters[Parameter::S10] = RealT{0.0};
        data.parameters[Parameter::S12] = RealT{0.0};

        // Terminal current of 0.8 + j0.2 p.u. at the bus with voltage 1 + j0.1
        data.initial_values[InitialValue::ir] = RealT{0.82} / RealT{1.01};
        data.initial_values[InitialValue::ii] = RealT{-0.12} / RealT{1.01};

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.0, 0.1);
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        bus.initialize();

        gen.allocate();
        gen.initialize();
        gen.evaluateResidual();

        const auto& f      = gen.getResidual();
        const auto* f_data = f.getData();
        const auto  tol    = steadyStateTolerance(data);
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol))
          {
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks GENSAL uses the configured system frequency base.
       */
      TestOutcome frequency_base()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.0, 0.0);
        auto                                  data = makeGensalData();
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        bus.initialize();

        gen.setSystemBase(50.0, 100.0e6);
        gen.allocate();

        auto* y  = gen.y().getData();
        auto* yp = gen.yp().getData();
        y[1]     = 1.0;
        yp[0]    = TWO<RealT> * std::numbers::pi_v<RealT> * 50.0;

        gen.y().setDataUpdated();
        gen.yp().setDataUpdated();
        gen.evaluateResidual();

        const auto* f  = gen.getResidual().getData();
        success       *= isEqual(f[0], 0.0, tol_);

        return success.report(__func__);
      }

      /**
       * @brief Checks monitored terminal current and power use system base.
       */
      TestOutcome monitor_system_base()
      {
        TestStatus success = true;

        using Parameter = typename GensalDataT::Parameters;
        using Variable  = typename GensalDataT::MonitorableVariables;

        auto data                       = makeGensalData();
        data.parameters[Parameter::mva] = RealT{50.0};
        data.monitored_variables.insert(Variable::ir);
        data.monitored_variables.insert(Variable::p);

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.0, 0.0);
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        bus.initialize();

        gen.setSystemBase(60.0, 100.0e6);
        gen.allocate();
        gen.initialize();
        gen.evaluateResidual();

        RealT                                     time = 0.0;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(gen.getMonitor());

        std::stringstream os;
        monitor.addSink({Model::VariableMonitorFormat::CSV}, os);
        monitor.print();

        auto values = Tokenizer<RealT>(os.str(), ',')();
        if (values.size() == 3)
        {
          success *= isEqual(values[1], 1.0, tol_);
          success *= isEqual(values[2], 1.0, tol_);
        }
        else
        {
          success = false;
        }

        return success.report(__func__);
      }

      /**
       * @brief Verifies residual equations against hard-coded values.
       */
      TestOutcome hard_coded_residual()
      {
        TestStatus success = true;

        using Parameter = typename GensalDataT::Parameters;

        auto data                         = makeGensalData();
        data.parameters[Parameter::H]     = RealT{0.5};
        data.parameters[Parameter::D]     = RealT{-1.0};
        data.parameters[Parameter::Ra]    = RealT{0.5};
        data.parameters[Parameter::Tdop]  = RealT{2.0};
        data.parameters[Parameter::Tdopp] = RealT{4.0};
        data.parameters[Parameter::Tqopp] = RealT{5.0};
        data.parameters[Parameter::Xd]    = RealT{2.0};
        data.parameters[Parameter::Xdp]   = RealT{1.0};
        data.parameters[Parameter::Xdpp]  = RealT{0.5};
        data.parameters[Parameter::Xq]    = RealT{1.5};
        data.parameters[Parameter::Xl]    = RealT{0.25};
        data.parameters[Parameter::S10]   = RealT{0.0};
        data.parameters[Parameter::S12]   = RealT{0.0};

        ScalarT Vr1{1.0};
        ScalarT Vi1{1.0};

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(Vr1, Vi1);
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        // The machine carries only its five differential states; the algebraic
        // quantities the equations need are evaluated from them and the bus
        // voltage: psidpp = 1, vd = 1.5, vq = 2, ir = -2.5, ii = 3.5, id = 3.5,
        // iq = 2.5, telec = 5.125, ksat = 0.
        const std::vector<ScalarT> res_answer = {
            0.0,
            3.625,
            2.55,
            -0.41875,
            1.25};

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        bus.initialize();

        gen.allocate();

        auto* y  = gen.y().getData();
        auto* yp = gen.yp().getData();

        static constexpr auto pi = std::numbers::pi_v<RealT>;

        y[0] = pi;    // delta
        y[1] = 1.0;   // omega
        y[2] = 2.0;   // Eqp
        y[3] = 0.5;   // psidp
        y[4] = -0.75; // psiqpp

        yp[0] = 2.0 * pi * 60.0; // delta_dot
        yp[1] = -1.0;            // omega_dot
        yp[2] = 0.3;             // Eqp_dot
        yp[3] = -0.7;            // psidp_dot
        yp[4] = 0.9;             // psiqpp_dot

        gen.y().setDataUpdated();
        gen.yp().setDataUpdated();
        gen.evaluateResidual();
        auto&       residual      = gen.getResidual();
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

#ifdef GRIDKIT_ENABLE_ENZYME
      /**
       * @brief Checks Jacobian evaluation.
       */
      TestOutcome jacobian()
      {
        TestStatus success = true;

        auto tol = 10 * std::numeric_limits<RealT>::epsilon();

        std::vector<DependencyTracking::Variable::DependencyMap> dependency_tracking_jacobian = DependencyTrackingJacobian();
        std::vector<DependencyTracking::Variable::DependencyMap> enzyme_jacobian              = EnzymeJacobian();

        // Compare all five internal rows and both bus-current rows.
        const size_t expected_row_count  = 5 + 2;
        success                         *= dependency_tracking_jacobian.size() == expected_row_count;
        success                         *= enzyme_jacobian.size() == expected_row_count;
        const size_t row_count           = std::min(dependency_tracking_jacobian.size(),
                                          enzyme_jacobian.size());
        for (size_t i = 0; i < row_count; ++i)
        {
          success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i], tol));
        }

        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian()
      {
        DependencyTracking::Variable                               Vr1{1.0};
        DependencyTracking::Variable                               Vi1{0.0};
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>    bus(Vr1, Vi1);
        auto                                                       data = makeGensalData();
        PhasorDynamics::Gensal<DependencyTracking::Variable, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<DependencyTracking::Variable, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gen.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i + gen.size());
          bus.setResidualIndex(i, i + gen.size());
        }

        bus.initialize();
        gen.initialize();

        gen.updateTime(0.0, 1.0);

        gen.evaluateResidual();
        bus.evaluateResidual();

        bus.evaluateJacobian();
        gen.evaluateJacobian();
        auto* model_jacobian = gen.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Gensal DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        // The generator's CSR covers its five internal rows. Append the two
        // bus-current rows from the bus residual dependencies, folding the
        // even/odd (y/yp) variable numbers back to variable indices as
        // constructCsrFromDependencies() does. With alpha set to one above,
        // y and yp entries fold alike.
        auto        dependencies = GridKit::Testing::MapFromCsr(model_jacobian);
        const auto& bus_residual = bus.getResidual();
        for (IdxT i = 0; i < bus_residual.getSize(); ++i)
        {
          DependencyTracking::Variable::DependencyMap row;
          for (const auto& [number, value] : bus_residual.getData()[i].getDependencies())
          {
            row[number / 2] += value;
          }
          dependencies.push_back(std::move(row));
        }

        return dependencies;
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian()
      {
        ScalarT                               Vr1{1.0};
        ScalarT                               Vi1{0.0};
        PhasorDynamics::Bus<ScalarT, IdxT>    bus(Vr1, Vi1);
        auto                                  data = makeGensalData();
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

        LinearAlgebra::Vector<ScalarT, IdxT> h;
        h.resize(gen.sizeCurrents());
        bus.bindCurrents(h);
        gen.bindCurrents(h, 0);

        bus.allocate();
        gen.allocate();

        for (size_t i = 0; i < bus.size(); ++i)
        {
          bus.setVariableIndex(i, i + gen.size());
          bus.setResidualIndex(i, i + gen.size());
        }

        bus.initialize();
        gen.initialize();

        gen.updateTime(0.0, 1.0);

        gen.evaluateResidual();
        bus.evaluateResidual();

        bus.evaluateJacobian();
        gen.evaluateJacobian();
        gen.constructCsr();
        auto* model_jacobian = gen.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Gensal Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif
    }; // class GensalTests

  } // namespace Testing
} // namespace GridKit

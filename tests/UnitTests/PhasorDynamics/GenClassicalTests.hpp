/**
 * @file GenClassicalTests.hpp
 * @author Slaven Peles (peless@ornl.gov)
 * @author Abdourahman Barry (abdourahman@vt.edu)
 * @brief Tests for classical generator model.
 *
 */
#include <iostream>
#include <numbers>
#include <sstream>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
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
    class GenClassicalTests
    {
    private:
      using RealT                   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using GenClassicalDataT       = PhasorDynamics::GenClassicalData<RealT, IdxT>;
      static constexpr ScalarT tol_ = 10 * std::numeric_limits<ScalarT>::epsilon();

      static GenClassicalDataT makeGenClassicalData()
      {
        using Parameter    = typename GenClassicalDataT::Parameters;
        using InitialValue = typename GenClassicalDataT::InitialValues;
        using Buses        = typename GenClassicalDataT::Buses;

        GenClassicalDataT data;
        data.device_class               = "GenClassical";
        data.disambiguation_string      = "1";
        data.buses[Buses::bus]          = 1;
        data.parameters[Parameter::H]   = RealT{0.5};
        data.parameters[Parameter::D]   = RealT{0.0};
        data.parameters[Parameter::Ra]  = RealT{0.0};
        data.parameters[Parameter::Xdp] = RealT{0.5};

        data.initial_values[InitialValue::ir] = RealT{1.0};
        data.initial_values[InitialValue::ii] = RealT{0.0};

        return data;
      }

    public:
      GenClassicalTests()  = default;
      ~GenClassicalTests() = default;

      TestOutcome constructor()
      {
        TestStatus success = true;

        auto* bus  = new PhasorDynamics::Bus<ScalarT, IdxT>(1.0, 0.0);
        auto  data = makeGenClassicalData();

        auto* machine = new PhasorDynamics::GenClassical<ScalarT, IdxT>(data);
        machine->getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(bus);

        success *= (machine != nullptr);

        if (machine)
        {
          delete machine;
        }
        delete bus;

        return success.report(__func__);
      }

      /**
       * @brief Checks initialized state against hand-computed values.
       */
      TestOutcome initial()
      {
        TestStatus success = true;

        using Parameter    = typename GenClassicalDataT::Parameters;
        using InitialValue = typename GenClassicalDataT::InitialValues;

        auto data                       = makeGenClassicalData();
        data.parameters[Parameter::H]   = RealT{1.0};
        data.parameters[Parameter::D]   = RealT{1.0};
        data.parameters[Parameter::Ra]  = RealT{0.1};
        data.parameters[Parameter::Xdp] = RealT{2.3};

        data.initial_values[InitialValue::ir] = RealT{1.0};
        data.initial_values[InitialValue::ii] = RealT{2.0};

        const std::vector<ScalarT> var_answer = {
            3.0 * std::numbers::pi_v<RealT> / 4.0, // delta
            0.0,                                   // omega
            3.5,                                   // Te
            1.0,                                   // Ir
            2.0,                                   // Ii
        };

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 1.0);
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        bus.allocate();
        bus.initialize();
        gen.allocate();
        gen.initialize();

        const auto* y  = gen.y().getData();
        const auto* yp = gen.yp().getData();
        for (size_t i = 0; i < var_answer.size(); ++i)
        {
          if (!isEqual(y[i], var_answer[i], tol_))
          {
            std::cout << "Incorrect result: "
                      << y[i] << " != " << var_answer[i] << "\n";
            success = false;
            break;
          }

          if (!isEqual(yp[i], 0.0, tol_))
          {
            std::cout << "Incorrect result: "
                      << yp[i] << " != 0\n";
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks residual evaluation at initialized steady state.
       */
      TestOutcome residual()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 0.0);
        auto                                        data = makeGenClassicalData();
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        bus.allocate();
        bus.initialize();
        bus.evaluateResidual();

        gen.allocate();
        gen.initialize();
        gen.evaluateResidual();

        const auto& f      = gen.getResidual();
        const auto* f_data = f.getData();
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol_))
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

        using Parameter    = typename GenClassicalDataT::Parameters;
        using InitialValue = typename GenClassicalDataT::InitialValues;

        auto data                       = makeGenClassicalData();
        data.parameters[Parameter::H]   = RealT{1.0};
        data.parameters[Parameter::D]   = RealT{1.0};
        data.parameters[Parameter::Ra]  = RealT{0.6};
        data.parameters[Parameter::Xdp] = RealT{0.2};

        data.initial_values[InitialValue::ir] = RealT{1.0};
        data.initial_values[InitialValue::ii] = RealT{2.0};

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 1.0);
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        bus.allocate();
        bus.initialize();
        bus.evaluateResidual();

        gen.allocate();
        gen.initialize();
        gen.evaluateResidual();

        const auto& f      = gen.getResidual();
        const auto* f_data = f.getData();
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          if (!isEqual(f_data[i], 0.0, tol_))
          {
            success = false;
            break;
          }
        }

        return success.report(__func__);
      }

      /**
       * @brief Checks GenClassical uses the configured system frequency base.
       */
      TestOutcome frequency_base()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 0.0);
        auto                                        data = makeGenClassicalData();
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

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

        using Parameter = typename GenClassicalDataT::Parameters;
        using Variable  = typename GenClassicalDataT::MonitorableVariables;

        auto data                       = makeGenClassicalData();
        data.parameters[Parameter::mva] = RealT{50.0};
        data.monitored_variables.insert(Variable::ir);
        data.monitored_variables.insert(Variable::p);

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 0.0);
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        bus.allocate();
        bus.initialize();
        bus.evaluateResidual();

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
       * @brief Checks the speed output and the seeded pmech and efd inputs.
       */
      TestOutcome signals()
      {
        TestStatus success = true;

        using Parameter = typename GenClassicalDataT::Parameters;
        using Inputs    = PhasorDynamics::GenClassicalSignalInputs;
        using Outputs   = PhasorDynamics::GenClassicalSignalOutputs;

        auto data                       = makeGenClassicalData();
        data.parameters[Parameter::mva] = RealT{50.0};

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 0.0);
        Signals::SignalConnector<ScalarT, IdxT>     speed;
        Signals::SignalConnector<ScalarT, IdxT>     pmech;
        Signals::SignalConnector<ScalarT, IdxT>     efd;
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        ScalarT pmech_value{0.0};
        ScalarT efd_value{0.0};
        IdxT    index{0};
        pmech.link(&pmech_value, &index);
        efd.link(&efd_value, &index);

        gen.getPorts().out.template get<Outputs::speed>().connect(&speed);
        gen.getPorts().in.template get<Inputs::pmech>().connect(&pmech);
        gen.getPorts().in.template get<Inputs::efd>().connect(&efd);

        bus.allocate();
        bus.initialize();
        bus.evaluateResidual();

        gen.setSystemBase(60.0, 100.0e6);
        gen.allocate();
        success *= gen.verify().passed();
        success *= speed.linked();

        gen.initialize();
        gen.evaluateResidual();

        // With Ra = 0 the seeded system-base mechanical power equals the terminal power.
        success *= isEqual(speed.read(), 0.0, tol_);
        success *= isEqual(pmech.read(), 1.0, tol_);
        success *= isEqual(efd.read(), std::sqrt(RealT{2.0}), tol_);

        const auto& f      = gen.getResidual();
        const auto* f_data = f.getData();
        for (std::size_t i = 0; i < f.getSize(); ++i)
        {
          success *= isEqual(f_data[i], 0.0, tol_);
        }

        return success.report(__func__);
      }

      /**
       * @brief Verifies residual equations against hard-coded values.
       */
      TestOutcome hard_coded_residual()
      {
        TestStatus success = true;

        using Parameter = typename GenClassicalDataT::Parameters;
        using Inputs    = PhasorDynamics::GenClassicalSignalInputs;

        auto data                       = makeGenClassicalData();
        data.parameters[Parameter::H]   = RealT{0.5};
        data.parameters[Parameter::D]   = RealT{-1.0};
        data.parameters[Parameter::Ra]  = RealT{0.5};
        data.parameters[Parameter::Xdp] = RealT{0.5};

        PhasorDynamics::Bus<ScalarT, IdxT>          bus(1.0, 1.0);
        Signals::SignalConnector<ScalarT, IdxT>     pmech;
        Signals::SignalConnector<ScalarT, IdxT>     efd;
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        ScalarT pmech_value{1.0};
        ScalarT efd_value{2.0};
        IdxT    index{0};
        pmech.link(&pmech_value, &index);
        efd.link(&efd_value, &index);

        gen.getPorts().in.template get<Inputs::pmech>().connect(&pmech);
        gen.getPorts().in.template get<Inputs::efd>().connect(&efd);

        const std::vector<ScalarT> res_answer = {
            0.0,
            -0.5,
            -6.0,
            2.0,
            -6.0};

        bus.allocate();
        bus.initialize();

        gen.allocate();

        auto* y  = gen.y().getData();
        auto* yp = gen.yp().getData();

        static constexpr auto pi = std::numbers::pi_v<RealT>;

        y[0] = pi;   // delta
        y[1] = 1.0;  // omega
        y[2] = 2.0;  // telec
        y[3] = -2.0; // ir
        y[4] = -4.0; // ii

        yp[0] = 2.0 * pi * 60.0; // delta_dot
        yp[1] = -1.5;            // omega_dot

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
      /// Only the last input, trip, depends on a solver variable.
      TestOutcome tripJacobian()
      {
        using namespace GridKit::PhasorDynamics;
        TestStatus                  success = true;
        Bus<ScalarT, IdxT>          bus(1.0, 0.0);
        GenClassical<ScalarT, IdxT> gen(makeGenClassicalData());
        gen.getBusPorts()[GenClassicalBuses::bus].connect(&bus);
        bus.allocate();
        gen.allocate();
        bus.setVariableIndex(0, gen.size());
        bus.setVariableIndex(1, gen.size() + 1);
        bus.initialize();
        gen.initialize();
        gen.setSignalIndices();
        gen.evaluateJacobian();
        const auto nnz = gen.nnz();

        ScalarT                                 trip   = 0.25;
        IdxT                                    column = gen.size() + bus.size();
        Signals::SignalConnector<ScalarT, IdxT> signal;
        signal.link(&trip, &column);
        gen.getPorts().in[GenClassicalSignalInputs::trip].connect(&signal);
        gen.setSignalIndices();
        gen.evaluateJacobian();
        gen.constructCsr();
        const auto rows  = MapFromCsr(gen.getCsrJacobian());
        success         *= isEqual(rows[3].at(column), 1.0, tol_);
        success         *= isEqual(rows[3].at(gen.size() + 1), 1.5, tol_);

        column = INVALID_INDEX<IdxT>;
        gen.setSignalIndices();
        gen.evaluateJacobian();
        success *= gen.nnz() == nnz;
        gen.constructCsr();
        success *= isEqual(MapFromCsr(gen.getCsrJacobian())[3].at(gen.size() + 1), 1.5, tol_);
        return success.report(__func__);
      }

      /**
       * @brief Checks Jacobian evaluation.
       */
      TestOutcome jacobian()
      {
        TestStatus success = true;

        auto tol = 10 * std::numeric_limits<RealT>::epsilon();

        std::vector<DependencyTracking::Variable::DependencyMap> dependency_tracking_jacobian = DependencyTrackingJacobian();
        std::vector<DependencyTracking::Variable::DependencyMap> enzyme_jacobian              = EnzymeJacobian();

        for (size_t i = 0; i < dependency_tracking_jacobian.size(); ++i)
        {
          success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i], tol));
        }

        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian()
      {
        DependencyTracking::Variable                                     Vr1{1.0};
        DependencyTracking::Variable                                     Vi1{1.0};
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>          bus(Vr1, Vi1);
        auto                                                             data = makeGenClassicalData();
        PhasorDynamics::GenClassical<DependencyTracking::Variable, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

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

        bus.evaluateResidual();
        gen.evaluateResidual();

        gen.evaluateJacobian();
        auto* model_jacobian = gen.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: GenClassical DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian()
      {
        ScalarT                                     Vr1{1.0};
        ScalarT                                     Vi1{1.0};
        PhasorDynamics::Bus<ScalarT, IdxT>          bus(Vr1, Vi1);
        auto                                        data = makeGenClassicalData();
        PhasorDynamics::GenClassical<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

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

        bus.evaluateResidual();
        gen.evaluateResidual();

        bus.evaluateJacobian();
        gen.evaluateJacobian();
        gen.constructCsr();
        auto* model_jacobian = gen.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: GenClassical Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif
    }; // class GenClassicalTests

  } // namespace Testing
} // namespace GridKit

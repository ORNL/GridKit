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

      /// With no current the saturation input is the terminal voltage.
      TestOutcome saturation()
      {
        using Parameter    = typename GensalDataT::Parameters;
        using Initial      = typename GensalDataT::InitialValues;
        using Internal     = PhasorDynamics::GensalInternalVariables;
        TestStatus success = true;

        auto data                           = makeGensalData();
        data.initial_values[Initial::ir]    = RealT{0};
        data.initial_values[Initial::ii]    = RealT{0};
        data.parameters[Parameter::S12]     = RealT{0.04};
        data.parameters[Parameter::SatFunc] = IdxT{1};

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.15, 0.0);
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<PhasorDynamics::GensalBuses::bus>().connect(&bus);
        bus.allocate();
        bus.initialize();
        gen.allocate();
        success *= (gen.initialize() == 0);

        // x S(x) = 1.2 (x - 1)^2.
        auto*      y    = gen.y().getData();
        const auto row  = static_cast<size_t>(Internal::KSAT);
        success        *= isEqual(y[row], 0.027 / 1.15, tol_);
        gen.evaluateResidual();
        success                               *= isEqual(gen.getResidual().getData()[row], 0.0, tol_);
        y[static_cast<size_t>(Internal::EPQ)]  = 1.2;
        gen.evaluateResidual();
        success *= isEqual(gen.getResidual().getData()[row], y[row] - 0.04, tol_);

        data.parameters[Parameter::SatFunc] = IdxT{3};
        PhasorDynamics::Gensal<ScalarT, IdxT> invalid(data);
        invalid.getBusPorts().template get<PhasorDynamics::GensalBuses::bus>().connect(&bus);
        success *= !invalid.verify().passed();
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
       * @brief Checks GENSAL uses the configured system frequency base.
       */
      TestOutcome frequency_base()
      {
        TestStatus success = true;

        PhasorDynamics::Bus<ScalarT, IdxT>    bus(1.0, 0.0);
        auto                                  data = makeGensalData();
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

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

        const std::vector<ScalarT> res_answer = {
            0.0,
            0.0,
            2.2083333333333335,
            -1.028125,
            0.65,
            0.0,
            0.2,
            -1.1,
            -1.4,
            1.8125,
            0.5,
            0.25,
            2.95,
            -1.25};

        bus.allocate();
        bus.initialize();

        gen.allocate();

        auto* y  = gen.y().getData();
        auto* yp = gen.yp().getData();

        static constexpr auto pi = std::numbers::pi_v<RealT>;

        y[0]  = pi;    // delta
        y[1]  = 1.0;   // omega
        y[2]  = 2.0;   // Eqp
        y[3]  = 0.5;   // psidp
        y[4]  = -0.75; // psiqpp
        y[5]  = 1.0;   // psidpp
        y[6]  = 0.2;   // ksat
        y[7]  = 0.4;   // vd
        y[8]  = 0.6;   // vq
        y[9]  = 1.5;   // telec
        y[10] = 0.25;  // id
        y[11] = -0.5;  // iq
        y[12] = 0.75;  // ir
        y[13] = -0.25; // ii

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

        using Parameter = typename GensalDataT::Parameters;
        auto       data = makeGensalData();
        const auto tol  = 10 * std::numeric_limits<RealT>::epsilon();
        for (const IdxT mode : {IdxT{0}, IdxT{1}, IdxT{2}})
        {
          // Start with saturation disabled and the default selector omitted.
          if (mode != 0)
          {
            data.parameters[Parameter::SatFunc] = mode;
            data.parameters[Parameter::S10]     = RealT{0.03};
            data.parameters[Parameter::S12]     = RealT{0.4};
          }
          const auto tracked  = DependencyTrackingJacobian(data);
          const auto enzyme   = EnzymeJacobian(data);
          // Enzyme also includes the two bus rows after the machine rows.
          success            *= (enzyme.size() == tracked.size() + 2);
          for (size_t i = 0; i < tracked.size() && i < enzyme.size(); ++i)
          {
            success *= GridKit::Testing::isEqual(tracked[i], enzyme[i], tol);
          }
        }

        return success.report(__func__);
      }

    private:
      std::vector<DependencyTracking::Variable::DependencyMap> DependencyTrackingJacobian(const GensalDataT& data)
      {
        DependencyTracking::Variable                               Vr1{1.0};
        DependencyTracking::Variable                               Vi1{0.0};
        PhasorDynamics::Bus<DependencyTracking::Variable, IdxT>    bus(Vr1, Vi1);
        PhasorDynamics::Gensal<DependencyTracking::Variable, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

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
        auto* model_jacobian = gen.getCsrJacobian();
        auto& output_stream  = Log::misc();
        output_stream << "Sparse Csr Matrix: Gensal DependencyTracking Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }

      std::vector<DependencyTracking::Variable::DependencyMap> EnzymeJacobian(const GensalDataT& data)
      {
        ScalarT                               Vr1{1.0};
        ScalarT                               Vi1{0.0};
        PhasorDynamics::Bus<ScalarT, IdxT>    bus(Vr1, Vi1);
        PhasorDynamics::Gensal<ScalarT, IdxT> gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GensalBuses::bus>().connect(&bus);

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
        output_stream << "Sparse Csr Matrix: Gensal Enzyme Jacobian\n";
        model_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(model_jacobian);
      }
#endif
    }; // class GensalTests

  } // namespace Testing
} // namespace GridKit

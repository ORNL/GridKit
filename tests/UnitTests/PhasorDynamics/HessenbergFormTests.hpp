#include <string>
#include <vector>

#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    /// Checks that each component's residual has the semi-explicit form
    /// F = f - M yp, with M the 0/1 diagonal from tag()
    template <class ScalarT, typename IdxT>
    class HessenbergFormTests
    {
    private:
      using RealT          = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;
      using VectorT        = typename PhasorDynamics::Component<ScalarT, IdxT>::VectorT;
      using DependencyMapT = DependencyTracking::Variable::DependencyMap;

    public:
      HessenbergFormTests()  = default;
      ~HessenbergFormTests() = default;

      TestOutcome branch()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus1, bus2;
        system->addBus(&bus1);
        system->addBus(&bus2);

        PhasorDynamics::Branch<ScalarT, IdxT> branch(&bus1, &bus2, PhasorDynamics::BranchData<RealT, IdxT>{});
        system->addComponent(&branch);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome bus()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::Bus<ScalarT, IdxT> bus;
        system->addBus(&bus);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome ieeet1()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus;
        system->addBus(&bus);

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected time-constant-floor warning from the default parameters.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        PhasorDynamics::Exciter::Ieeet1<ScalarT, IdxT> exciter(&bus, PhasorDynamics::Exciter::Ieeet1Data<RealT, IdxT>{});
        Log::setVerbosity(previous_verbosity);
        system->addComponent(&exciter);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome esdc1a()
      {
        using Data    = PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT>;
        using Buses   = typename Data::Buses;
        using Outputs = typename Data::SignalOutputs;
        using Params  = typename Data::Parameters;

        constexpr IdxT bus_id = static_cast<IdxT>(1);
        constexpr IdxT efd_id = static_cast<IdxT>(1);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = bus_id;
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);

        data.signal.resize(1);
        data.signal[0].signal_id = efd_id;
        data.signal[0].name      = "Field Voltage";

        Data esdc1a_data;
        esdc1a_data.device_class                 = "Esdc1a";
        esdc1a_data.disambiguation_string        = "esdc1a_system";
        esdc1a_data.buses[Buses::bus]            = bus_id;
        esdc1a_data.parameters[Params::Tr]       = static_cast<RealT>(0.02);
        esdc1a_data.parameters[Params::Tb]       = static_cast<RealT>(0.5);
        esdc1a_data.parameters[Params::UEL]      = static_cast<IdxT>(2);
        esdc1a_data.signal_outputs[Outputs::efd] = efd_id;
        data.esdc1a.push_back(esdc1a_data);

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);
        success *= hessenbergSystemMatches(data, __func__);

        return success.report(__func__);
      }

      TestOutcome load()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus;
        system->addBus(&bus);

        PhasorDynamics::LoadZ<ScalarT, IdxT> load(&bus, PhasorDynamics::LoadZData<RealT, IdxT>{});
        system->addComponent(&load);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome loadZIP()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::LoadZIP<ScalarT, IdxT> load(&bus, PhasorDynamics::LoadZIPData<RealT, IdxT>{});
        system->addComponent(&load);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome regca()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = static_cast<IdxT>(1);
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);
        data.regca.push_back(makeRegcaData());

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);
        success *= hessenbergSystemMatches(data, __func__);

        return success.report(__func__);
      }

      TestOutcome repca()
      {
        using Buses  = PhasorDynamics::Controller::RepcaBuses;
        using Inputs = PhasorDynamics::Controller::RepcaSignalInputs;
        using Params = PhasorDynamics::Controller::RepcaParameters;

        constexpr IdxT bus_id   = static_cast<IdxT>(1);
        constexpr IdxT input_id = static_cast<IdxT>(1);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = bus_id;
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);

        data.signal.resize(1);
        data.signal[0].signal_id = input_id;

        typename PhasorDynamics::SystemModelData<RealT, IdxT>::RepcaDataT repca_data;
        repca_data.buses[Buses::bus]         = bus_id;
        repca_data.signal_inputs[Inputs::ir] = input_id;
        repca_data.signal_inputs[Inputs::ii] = input_id;
        repca_data.signal_inputs[Inputs::p]  = input_id;
        repca_data.signal_inputs[Inputs::q]  = input_id;
        repca_data.parameters[Params::Tp]    = static_cast<RealT>(0.02);
        data.repca.push_back(repca_data);

        ScalarT input_value{};
        IdxT    input_index = INVALID_INDEX<IdxT>;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        system.getSignalNode(input_id)->link(&input_value, &input_index);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);

        return success.report(__func__);
      }

      TestOutcome gastpti()
      {
        using Outputs = PhasorDynamics::Governor::GastPtiSignalOutputs;
        using Params  = PhasorDynamics::Governor::GastPtiParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.signal.resize(1);
        data.signal[0].signal_id = static_cast<IdxT>(1);
        data.signal[0].name      = "Mechanical Power";

        auto& gastpti                          = data.gastpti.emplace_back();
        gastpti.device_class                   = "GastPti";
        gastpti.disambiguation_string          = "gastpti_test";
        gastpti.parameters[Params::Trate]      = static_cast<RealT>(100.0);
        gastpti.signal_outputs[Outputs::pmech] = static_cast<IdxT>(1);

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);
        success *= hessenbergSystemMatches(data, __func__);

        return success.report(__func__);
      }

      TestOutcome reecb()
      {
        using Data   = PhasorDynamics::Controller::ReecbData<RealT, IdxT>;
        using Buses  = typename Data::Buses;
        using Params = typename Data::Parameters;

        constexpr IdxT bus_id = static_cast<IdxT>(1);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = bus_id;
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);

        Data reecb_data;
        reecb_data.buses[Buses::bus]        = bus_id;
        reecb_data.parameters[Params::mva]  = static_cast<RealT>(100.0);
        reecb_data.parameters[Params::Tp]   = static_cast<RealT>(0.02);
        reecb_data.parameters[Params::Pmin] = static_cast<RealT>(-1.0);
        data.reecb.push_back(reecb_data);

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);
        success *= hessenbergSystemMatches(data, __func__);

        return success.report(__func__);
      }

      TestOutcome genrou()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::Genrou<ScalarT, IdxT> gen(&bus, PhasorDynamics::GenrouData<RealT, IdxT>{});
        system->addComponent(&gen);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome gensal()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::Gensal<ScalarT, IdxT> gen(&bus, PhasorDynamics::GensalData<RealT, IdxT>{});
        system->addComponent(&gen);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome genClassical()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::GenClassicalData<RealT, IdxT> data;
        PhasorDynamics::GenClassical<ScalarT, IdxT>   gen(&bus, data);
        system->addComponent(&gen);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome tgov1()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::SignalNode<ScalarT, IdxT>      pmech;
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> tgov1(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        tgov1.getPorts().out.template port<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        system->addComponent(&tgov1);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome hygov()
      {
        using Data    = PhasorDynamics::Governor::HygovData<RealT, IdxT>;
        using Outputs = typename Data::SignalOutputs;
        using Params  = typename Data::Parameters;

        constexpr IdxT pmech_id = static_cast<IdxT>(2);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.freq_base = 60.0;
        data.va_base   = 100.0e6;
        data.signal.resize(1);
        data.signal[0].signal_id = pmech_id;
        data.signal[0].name      = "Mechanical Power";

        Data hygov_data;
        hygov_data.device_class                   = "Hygov";
        hygov_data.disambiguation_string          = "hygov_system";
        hygov_data.parameters[Params::Trate]      = static_cast<RealT>(100.0);
        hygov_data.parameters[Params::Tnp]        = static_cast<RealT>(1.0);
        hygov_data.signal_outputs[Outputs::pmech] = pmech_id;
        data.hygov.push_back(hygov_data);

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= hasUnitMassForm(system, __func__);
        success *= hessenbergSystemMatches(data, __func__);

        return success.report(__func__);
      }

      TestOutcome sexsPti()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::SignalNode<ScalarT, IdxT>       efd;
        PhasorDynamics::Exciter::SexsPti<ScalarT, IdxT> exciter(&bus, makeSexsPtiData());
        exciter.getPorts().out.template port<PhasorDynamics::Exciter::SexsPtiSignalOutputs::efd>().connect(&efd);
        system->addComponent(&exciter);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome ieeest()
      {
        using Params = PhasorDynamics::Stabilizer::IeeestParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::SignalNode<ScalarT, IdxT> input;
        PhasorDynamics::SignalNode<ScalarT, IdxT> output;
        ScalarT                                   input_value{0.0};
        IdxT                                      input_index = INVALID_INDEX<IdxT>;
        input.link(&input_value, &input_index);

        // Non-unit time constants, so a time constant multiplying a derivative shows up as a non-unit mass.
        PhasorDynamics::Stabilizer::IeeestData<RealT, IdxT> data;
        data.parameters[Params::T1] = static_cast<RealT>(0.3);
        data.parameters[Params::T2] = static_cast<RealT>(0.7);
        data.parameters[Params::T3] = static_cast<RealT>(0.2);
        data.parameters[Params::T4] = static_cast<RealT>(1.5);
        data.parameters[Params::T5] = static_cast<RealT>(2.0);
        data.parameters[Params::T6] = static_cast<RealT>(2.5);

        PhasorDynamics::Stabilizer::Ieeest<ScalarT, IdxT> stabilizer(data);
        stabilizer.getPorts().in.template port<PhasorDynamics::Stabilizer::IeeestSignalInputs::input>().connect(&input);
        stabilizer.getPorts().out.template port<PhasorDynamics::Stabilizer::IeeestSignalOutputs::output>().connect(&output);
        system->addComponent(&stabilizer);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= hasUnitMassForm(*system, __func__);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome hierarchicalSystem()
      {
        using Data    = PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT>;
        using Buses   = typename Data::Buses;
        using Outputs = typename Data::SignalOutputs;
        using Params  = typename Data::Parameters;

        constexpr IdxT bus_id = static_cast<IdxT>(1);
        constexpr IdxT efd_id = static_cast<IdxT>(1);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = bus_id;
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);

        // The exciter is in a subsystem, on the top-level system's bus.
        PhasorDynamics::SystemModelData<RealT, IdxT> subsystem_data;
        subsystem_data.id    = "exciter_area";
        subsystem_data.level = static_cast<IdxT>(1);
        subsystem_data.signal.resize(1);
        subsystem_data.signal[0].signal_id = efd_id;
        subsystem_data.signal[0].name      = "Field Voltage";

        Data esdc1a_data;
        esdc1a_data.device_class                 = "Esdc1a";
        esdc1a_data.disambiguation_string        = "esdc1a_subsystem";
        esdc1a_data.buses[Buses::bus]            = bus_id;
        esdc1a_data.parameters[Params::Tr]       = static_cast<RealT>(0.02);
        esdc1a_data.parameters[Params::Tb]       = static_cast<RealT>(0.5);
        esdc1a_data.parameters[Params::UEL]      = static_cast<IdxT>(2);
        esdc1a_data.signal_outputs[Outputs::efd] = efd_id;
        subsystem_data.esdc1a.push_back(esdc1a_data);
        data.subsystems.push_back(subsystem_data);

        success *= hessenbergSystemMatches(data, __func__);

#ifdef GRIDKIT_ENABLE_ENZYME
        // The Jacobian of a subsystem evaluated directly doesn't depend on alpha.
        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        success *= system.setHessenbergForm(true) == 0;
        success *= system.allocate() == 0;
        success *= system.initialize() == 0;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* subsystem = system.getSubsystem(static_cast<IdxT>(0));

        subsystem->updateTime(static_cast<RealT>(0.0), static_cast<RealT>(0.5));
        success                                        *= subsystem->evaluateJacobian() == 0;
        const std::vector<DependencyMapT> jacobian_low  = MapFromCsr(subsystem->getCsrJacobian());

        subsystem->updateTime(static_cast<RealT>(0.0), static_cast<RealT>(2.5));
        success                                         *= subsystem->evaluateJacobian() == 0;
        const std::vector<DependencyMapT> jacobian_high  = MapFromCsr(subsystem->getCsrJacobian());

        success *= jacobian_low == jacobian_high;
#endif

        return success.report(__func__);
      }

      TestOutcome invalidHessenbergForm()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::Bus<ScalarT, IdxT> bus;
        system->addBus(&bus);

        // Hessenberg form is set on systems, not on single components.
        success *= bus.setHessenbergForm(true) != 0;

        success *= system->allocate() == 0;

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected error. Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= system->setHessenbergForm(true) != 0;
        Log::setVerbosity(previous_verbosity);

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

    private:
      /// Check F = f - M yp, with M the 0/1 diagonal from tag(). Tagged rows
      /// change by -yp, the other rows don't depend on yp.
      bool hasUnitMassForm(PhasorDynamics::SystemModel<ScalarT, IdxT>& system, const std::string& name)
      {
        bool passed = system.tagDifferentiable() == 0;

        const IdxT               size = system.size();
        const std::vector<bool>& tag  = system.tag();
        ScalarT*                 yp   = system.yp().getData();
        const ScalarT*           f    = system.getResidual().getData();

        for (IdxT row = 0; row < size; ++row)
        {
          yp[row] = static_cast<ScalarT>(0.0);
        }
        system.yp().setDataUpdated();
        passed = (system.evaluateResidual() == 0) && passed;
        VectorT residual_without_yp(size);
        passed                      = (residual_without_yp.allocate(memory::HOST) == 0) && passed;
        passed                      = (residual_without_yp.copyFromExternal(system.getResidual()) == 0) && passed;
        const ScalarT* f_without_yp = residual_without_yp.getData();

        for (IdxT row = 0; row < size; ++row)
        {
          yp[row] = static_cast<ScalarT>(row + 1);
        }
        system.yp().setDataUpdated();
        passed = (system.evaluateResidual() == 0) && passed;

        for (IdxT row = 0; row < size; ++row)
        {
          bool row_passed = false;
          if (tag[row])
          {
            row_passed = isEqual(f[row], f_without_yp[row] - yp[row]);
          }
          else
          {
            row_passed = f[row] == f_without_yp[row];
          }
          if (!row_passed)
          {
            Log::error() << name << ": residual row " << row << " is not in f - M yp form (tag "
                         << tag[row] << ", F(0) = " << f_without_yp[row] << ", F(yp) = " << f[row]
                         << ", yp = " << yp[row] << ")\n";
          }
          passed = passed && row_passed;
        }

#ifdef GRIDKIT_ENABLE_ENZYME
        // The Jacobian is df/dy - alpha M, so changing alpha changes only the tagged diagonal entries.
        const RealT alpha_low  = static_cast<RealT>(0.5);
        const RealT alpha_high = static_cast<RealT>(2.5);

        system.updateTime(static_cast<RealT>(0.0), alpha_low);
        passed                                         = (system.evaluateJacobian() == 0) && passed;
        const std::vector<DependencyMapT> jacobian_low = MapFromCsr(system.getCsrJacobian());

        system.updateTime(static_cast<RealT>(0.0), alpha_high);
        passed                                          = (system.evaluateJacobian() == 0) && passed;
        const std::vector<DependencyMapT> jacobian_high = MapFromCsr(system.getCsrJacobian());

        for (IdxT row = 0; row < size; ++row)
        {
          const DependencyMapT& row_low  = jacobian_low[row];
          const DependencyMapT& row_high = jacobian_high[row];

          const bool has_diagonal = row_high.contains(row);
          bool       row_passed   = row_low.size() == row_high.size();
          if (tag[row] && !has_diagonal)
          {
            row_passed = false;
          }
          for (const auto& entry : row_high)
          {
            const IdxT column = entry.first;
            if (!row_low.contains(column))
            {
              row_passed = false;
            }
            else if (tag[row] && column == row)
            {
              row_passed = row_passed && isEqual(entry.second, row_low.at(column) - (alpha_high - alpha_low));
            }
            else
            {
              row_passed = row_passed && (entry.second == row_low.at(column));
            }
          }
          if (!row_passed)
          {
            Log::error() << name << ": Jacobian row " << row << " does not change by -alpha M (tag "
                         << tag[row] << ", diagonal entry " << has_diagonal << ")\n";
          }
          passed = passed && row_passed;
        }
#endif

        return passed;
      }

      /// Check that the system in Hessenberg form gives f and df/dy of the
      /// same system's F = f - M yp
      bool hessenbergSystemMatches(const PhasorDynamics::SystemModelData<RealT, IdxT>& data, const std::string& name)
      {
        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        PhasorDynamics::SystemModel<ScalarT, IdxT> hessenberg_system(data);

        bool passed = hessenberg_system.setHessenbergForm(true) == 0;
        passed      = (system.allocate() == 0) && passed;
        passed      = (hessenberg_system.allocate() == 0) && passed;
        passed      = (system.initialize() == 0) && passed;
        passed      = (hessenberg_system.initialize() == 0) && passed;
        passed      = (system.tagDifferentiable() == 0) && passed;
        passed      = (hessenberg_system.tagDifferentiable() == 0) && passed;

        const IdxT               size          = system.size();
        const std::vector<bool>& tag           = system.tag();
        ScalarT*                 yp            = system.yp().getData();
        ScalarT*                 hessenberg_yp = hessenberg_system.yp().getData();
        const ScalarT*           f             = system.getResidual().getData();
        const ScalarT*           hessenberg_f  = hessenberg_system.getResidual().getData();

        passed = (hessenberg_system.size() == size) && passed;

        // The solver gets the same initial yp from both systems.
        for (IdxT row = 0; row < size; ++row)
        {
          if (hessenberg_yp[row] != yp[row])
          {
            Log::error() << name << ": initial yp row " << row << " differs in Hessenberg form\n";
            passed = false;
          }
        }

        for (IdxT row = 0; row < size; ++row)
        {
          yp[row]            = static_cast<ScalarT>(row + 1);
          hessenberg_yp[row] = static_cast<ScalarT>(row + 1);
        }
        system.yp().setDataUpdated();
        hessenberg_system.yp().setDataUpdated();

        const RealT alpha = static_cast<RealT>(2.5);
        system.updateTime(static_cast<RealT>(0.0), alpha);
        hessenberg_system.updateTime(static_cast<RealT>(0.0), alpha);

        passed = (system.evaluateResidual() == 0) && passed;
        passed = (hessenberg_system.evaluateResidual() == 0) && passed;

        for (IdxT row = 0; row < size; ++row)
        {
          bool row_passed = false;
          if (tag[row])
          {
            row_passed = isEqual(f[row], hessenberg_f[row] - yp[row]);
          }
          else
          {
            row_passed = f[row] == hessenberg_f[row];
          }
          if (!row_passed)
          {
            Log::error() << name << ": residual row " << row << " in Hessenberg form is not f (tag "
                         << tag[row] << ", F = " << f[row] << ", f = " << hessenberg_f[row]
                         << ", yp = " << yp[row] << ")\n";
          }
          passed = passed && row_passed;
        }

#ifdef GRIDKIT_ENABLE_ENZYME
        passed                                                = (system.evaluateJacobian() == 0) && passed;
        passed                                                = (hessenberg_system.evaluateJacobian() == 0) && passed;
        const std::vector<DependencyMapT> jacobian            = MapFromCsr(system.getCsrJacobian());
        const std::vector<DependencyMapT> hessenberg_jacobian = MapFromCsr(hessenberg_system.getCsrJacobian());

        for (IdxT row = 0; row < size; ++row)
        {
          const DependencyMapT& row_entries            = jacobian[row];
          const DependencyMapT& hessenberg_row_entries = hessenberg_jacobian[row];

          bool row_passed = row_entries.size() == hessenberg_row_entries.size();
          for (const auto& entry : row_entries)
          {
            const IdxT column = entry.first;
            if (!hessenberg_row_entries.contains(column))
            {
              row_passed = false;
            }
            else if (tag[row] && column == row)
            {
              row_passed = row_passed && isEqual(entry.second, hessenberg_row_entries.at(column) - alpha);
            }
            else
            {
              row_passed = row_passed && (entry.second == hessenberg_row_entries.at(column));
            }
          }
          if (!row_passed)
          {
            Log::error() << name << ": Jacobian row " << row << " in Hessenberg form is not df/dy (tag "
                         << tag[row] << ")\n";
          }
          passed = passed && row_passed;
        }
#endif

        return passed;
      }

      auto makeSexsPtiData() -> PhasorDynamics::Exciter::SexsPtiData<RealT, IdxT>
      {
        using Params = PhasorDynamics::Exciter::SexsPtiParameters;

        PhasorDynamics::Exciter::SexsPtiData<RealT, IdxT> data;
        data.device_class               = "SexsPti";
        data.disambiguation_string      = "sexspti_test";
        data.parameters[Params::Ta]     = static_cast<RealT>(0.1);
        data.parameters[Params::Tb]     = static_cast<RealT>(0.5);
        data.parameters[Params::Te]     = static_cast<RealT>(0.8);
        data.parameters[Params::K]      = static_cast<RealT>(10.0);
        data.parameters[Params::Efdmax] = static_cast<RealT>(5.0);
        data.parameters[Params::Efdmin] = static_cast<RealT>(-5.0);
        return data;
      }

      auto makeRegcaData() -> PhasorDynamics::Converter::RegcaData<RealT, IdxT>
      {
        using Params        = PhasorDynamics::Converter::RegcaParameters;
        using Buses         = PhasorDynamics::Converter::RegcaBuses;
        using InitialValues = PhasorDynamics::Converter::RegcaInitialValues;

        PhasorDynamics::Converter::RegcaData<RealT, IdxT> data;
        data.device_class               = "Regca";
        data.disambiguation_string      = "regca_test";
        data.buses[Buses::bus]          = static_cast<IdxT>(1);
        data.parameters[Params::mva]    = static_cast<RealT>(100.0);
        data.parameters[Params::Tg]     = static_cast<RealT>(0.02);
        data.parameters[Params::TM]     = static_cast<RealT>(0.02);
        data.parameters[Params::Rqmax]  = static_cast<RealT>(999.0);
        data.parameters[Params::Rqmin]  = static_cast<RealT>(-999.0);
        data.parameters[Params::Rpmax]  = static_cast<RealT>(999.0);
        data.parameters[Params::sL]     = true;
        data.parameters[Params::IL1]    = static_cast<RealT>(1.1);
        data.parameters[Params::VL0]    = static_cast<RealT>(0.4);
        data.parameters[Params::VL1]    = static_cast<RealT>(0.9);
        data.parameters[Params::VA0]    = static_cast<RealT>(0.4);
        data.parameters[Params::VA1]    = static_cast<RealT>(0.9);
        data.parameters[Params::Vhvmax] = static_cast<RealT>(1.2);

        data.initial_values[InitialValues::ir] = static_cast<RealT>(1.0);
        data.initial_values[InitialValues::ii] = static_cast<RealT>(0.0);
        return data;
      }
    };

  } // namespace Testing
} // namespace GridKit

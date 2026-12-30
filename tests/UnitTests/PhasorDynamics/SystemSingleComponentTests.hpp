#include <iomanip>

#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentRegistry.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    /// Smoke test for components (single component connected to an infinite bus)
    /// through the system model with the minimal constructors
    template <class ScalarT, typename IdxT>
    class SystemSingleComponentTests
    {
    private:
      using RealT = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

    public:
      SystemSingleComponentTests()  = default;
      ~SystemSingleComponentTests() = default;

      TestOutcome branch()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus1, bus2;
        system->addBus(&bus1);
        system->addBus(&bus2);

        PhasorDynamics::Branch<ScalarT, IdxT> branch(PhasorDynamics::BranchData<RealT, IdxT>{});
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus1>().connect(&bus1);
        branch.getBusPorts().template get<GridKit::PhasorDynamics::BranchBuses::bus2>().connect(&bus2);
        system->addComponent(&branch);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == 0;
        success *= system->size() == branch.size();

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
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == bus.size();

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome ieeet1()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        const auto previous_verbosity = Log::verbosity();
        // Suppress the expected time-constant-floor warning from the default parameters.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        PhasorDynamics::Exciter::Ieeet1<ScalarT, IdxT> exciter(PhasorDynamics::Exciter::Ieeet1Data<RealT, IdxT>{});
        exciter.getBusPorts().template get<GridKit::PhasorDynamics::Exciter::Ieeet1Buses::bus>().connect(&bus);
        Log::setVerbosity(previous_verbosity);
        system->addComponent(&exciter);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == exciter.size();

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      /// ESDC1A through the production path: model data to system
      /// construction to required bus and field-voltage signal wiring. UEL
      /// mode 2 makes zero field voltage an admissible standalone state.
      TestOutcome esdc1a()
      {
        using Data    = PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT>;
        using Buses   = typename Data::Buses;
        using Outputs = typename Data::SignalOutputs;
        using Params  = typename Data::Parameters;
        using Vars    = PhasorDynamics::Exciter::Esdc1aInternalVariables;

        constexpr IdxT bus_id = static_cast<IdxT>(0);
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
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Exciter::ESDC1A_MANIFEST, esdc1a_data));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        auto* efd  = system.getSignalConnector(efd_id);
        success   *= efd->linked();
        success   *= efd->getVariableIndex() == static_cast<IdxT>(Vars::EFD);

        auto missing_bus_data = data;
        missing_bus_data.devices[0].buses.clear();

        PhasorDynamics::SystemModel<ScalarT, IdxT> missing_bus_system(missing_bus_data);
        const auto                                 previous_verbosity = Log::verbosity();
        // Suppress the expected missing-bus configuration error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= !missing_bus_system.verify().passed();

        auto unknown_bus_data                    = data;
        unknown_bus_data.devices[0].buses["bus"] = static_cast<IdxT>(1);
        bool rejected_unknown_bus                = false;
        try
        {
          PhasorDynamics::SystemModel<ScalarT, IdxT> unknown_bus_system(unknown_bus_data);
        }
        catch (const std::runtime_error&)
        {
          rejected_unknown_bus = true;
        }
        success *= rejected_unknown_bus;
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      /// SCRX from model data, with its bus and field-voltage signal.
      TestOutcome scrx()
      {
        using Data    = PhasorDynamics::Exciter::ScrxData<RealT, IdxT>;
        using Buses   = typename Data::Buses;
        using Outputs = typename Data::SignalOutputs;
        using Vars    = PhasorDynamics::Exciter::ScrxInternalVariables;

        constexpr IdxT bus_id = static_cast<IdxT>(0);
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

        Data scrx_data;
        scrx_data.device_class                 = "Scrx";
        scrx_data.disambiguation_string        = "scrx_system";
        scrx_data.buses[Buses::bus]            = bus_id;
        scrx_data.signal_outputs[Outputs::efd] = efd_id;
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Exciter::SCRX_MANIFEST, scrx_data));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        auto* efd  = system.getSignalConnector(efd_id);
        success   *= efd->linked();
        success   *= efd->getVariableIndex() == static_cast<IdxT>(Vars::EFD);

        data.devices[0].buses.clear();
        PhasorDynamics::SystemModel<ScalarT, IdxT> missing_bus_system(data);
        const auto                                 previous_verbosity = Log::verbosity();
        // Suppress the expected missing-bus configuration error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= !missing_bus_system.verify().passed();
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

      TestOutcome load()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::LoadZ<ScalarT, IdxT> load(PhasorDynamics::LoadZData<RealT, IdxT>{});
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZBuses::bus>().connect(&bus);
        system->addComponent(&load);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == load.size();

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

        PhasorDynamics::LoadZIP<ScalarT, IdxT> load(PhasorDynamics::LoadZIPData<RealT, IdxT>{});
        load.getBusPorts().template get<GridKit::PhasorDynamics::LoadZIPBuses::bus>().connect(&bus);
        system->addComponent(&load);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == load.size();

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
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Converter::REGCA_MANIFEST, makeRegcaData()));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size()
                   == static_cast<IdxT>(Utilities::enum_size<PhasorDynamics::Converter::RegcaInternalVariables>());

        return success.report(__func__);
      }

      TestOutcome repca()
      {
        using Buses  = PhasorDynamics::Controller::RepcaBuses;
        using Inputs = PhasorDynamics::Controller::RepcaSignalInputs;
        using Params = PhasorDynamics::Controller::RepcaParameters;
        using Vars   = PhasorDynamics::Controller::RepcaInternalVariables;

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

        PhasorDynamics::Controller::RepcaData<RealT, IdxT> repca_data;
        repca_data.buses[Buses::bus]         = bus_id;
        repca_data.signal_inputs[Inputs::ir] = input_id;
        repca_data.signal_inputs[Inputs::ii] = input_id;
        repca_data.signal_inputs[Inputs::p]  = input_id;
        repca_data.signal_inputs[Inputs::q]  = input_id;
        repca_data.parameters[Params::Tp]    = static_cast<RealT>(0.02);
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Controller::REPCA_MANIFEST, repca_data));

        ScalarT input_value{};
        IdxT    input_index = INVALID_INDEX<IdxT>;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        system.getSignalConnector(input_id)->link(&input_value, &input_index);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        return success.report(__func__);
      }

      /// Construct GASTPTI through the production system-data path.
      TestOutcome gastpti()
      {
        using Outputs = PhasorDynamics::Governor::GastPtiSignalOutputs;
        using Params  = PhasorDynamics::Governor::GastPtiParameters;
        using Vars    = PhasorDynamics::Governor::GastPtiInternalVariables;

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.signal.resize(1);
        data.signal[0].signal_id = static_cast<IdxT>(1);
        data.signal[0].name      = "Mechanical Power";

        PhasorDynamics::Governor::GastPtiData<RealT, IdxT> gastpti;
        gastpti.device_class                   = "GastPti";
        gastpti.disambiguation_string          = "gastpti_test";
        gastpti.parameters[Params::Trate]      = static_cast<RealT>(100.0);
        gastpti.signal_outputs[Outputs::pmech] = static_cast<IdxT>(1);
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Governor::GASTPTI_MANIFEST, gastpti));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        return success.report(__func__);
      }

      /// REECB through the production data path.
      TestOutcome reecb()
      {
        using Data   = PhasorDynamics::Controller::ReecbData<RealT, IdxT>;
        using Buses  = typename Data::Buses;
        using Params = typename Data::Parameters;
        using Vars   = PhasorDynamics::Controller::ReecbInternalVariables;

        constexpr IdxT bus_id = static_cast<IdxT>(1);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.bus.resize(1);
        data.bus[0].bus_id   = bus_id;
        data.bus[0].bus_type = PhasorDynamics::BusData<RealT, IdxT>::BusType::SLACK;

        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vr] = static_cast<RealT>(1.0);
        data.bus[0].initial_values[PhasorDynamics::BusInitialValues::Vi] = static_cast<RealT>(0.0);

        Data reecb_data;
        using IV                  = typename decltype(reecb_data)::InitialValues;
        reecb_data.initial_values = {
            {IV::iqcmd, 0.1},
            {IV::ipcmd, 0.4},
            {IV::pe, 0.4},
            {IV::qgen, 0.1},
            {IV::qext, 0.1},
            {IV::pref, 0.4},
        };
        reecb_data.buses[Buses::bus]        = bus_id;
        reecb_data.parameters[Params::mva]  = static_cast<RealT>(100.0);
        reecb_data.parameters[Params::Tp]   = static_cast<RealT>(0.02);
        reecb_data.parameters[Params::Pmin] = static_cast<RealT>(-1.0);
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Controller::REECB_MANIFEST, reecb_data));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        return success.report(__func__);
      }

      TestOutcome genrou()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(1.0, 0.0);
        system->addBus(&bus);

        PhasorDynamics::Genrou<ScalarT, IdxT> gen(PhasorDynamics::GenrouData<RealT, IdxT>{});
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);
        system->addComponent(&gen);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == gen.size();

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
        PhasorDynamics::GenClassical<ScalarT, IdxT>   gen(data);
        gen.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);
        system->addComponent(&gen);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == gen.size();

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      TestOutcome tgov1()
      {
        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT>* system = new PhasorDynamics::SystemModel<ScalarT, IdxT>();

        Signals::SignalConnector<ScalarT, IdxT>        pmech;
        PhasorDynamics::Governor::Tgov1<ScalarT, IdxT> tgov1(PhasorDynamics::Governor::Tgov1Data<RealT, IdxT>{});
        tgov1.getPorts().out.template get<PhasorDynamics::Governor::Tgov1SignalOutputs::pmech>().connect(&pmech);
        system->addComponent(&tgov1);

        success *= system->allocate() == 0;
        success *= system->initialize() == 0;
        success *= system->evaluateResidual() == 0;
        success *= system->evaluateJacobian() == 0;
        success *= system->size() == tgov1.size();

        delete system;
        system = nullptr;

        return success.report(__func__);
      }

      /// HYGOV through the production path: model data to system
      /// construction to signal wiring. The declared pmech signal starts at
      /// zero mechanical power, an admissible operating point.
      TestOutcome hygov()
      {
        using Data    = PhasorDynamics::Governor::HygovData<RealT, IdxT>;
        using Outputs = typename Data::SignalOutputs;
        using Params  = typename Data::Parameters;
        using Vars    = PhasorDynamics::Governor::HygovInternalVariables;

        constexpr IdxT pmech_id = static_cast<IdxT>(2);

        TestStatus success = true;

        PhasorDynamics::SystemModelData<RealT, IdxT> data;
        data.freq_base = 60.0;
        data.va_base   = 100.0e6;
        data.signal.resize(1);
        data.signal[0].signal_id = pmech_id;
        data.signal[0].name      = "Mechanical Power";

        Data hygov_data;
        using IV                                  = typename Data::InitialValues;
        hygov_data.initial_values                 = {{IV::pref, 0.01}, {IV::gate, 0.25}};
        hygov_data.device_class                   = "Hygov";
        hygov_data.disambiguation_string          = "hygov_system";
        hygov_data.parameters[Params::Trate]      = static_cast<RealT>(100.0);
        hygov_data.parameters[Params::Qnl]        = static_cast<RealT>(0.25);
        hygov_data.parameters[Params::Tnp]        = static_cast<RealT>(1.0);
        hygov_data.signal_outputs[Outputs::pmech] = pmech_id;
        data.devices.push_back(PhasorDynamics::deviceData(PhasorDynamics::Governor::HYGOV_MANIFEST, hygov_data));

        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);

        success *= system.allocate() == 0;
        success *= system.initialize() == 0;
        success *= system.tagDifferentiable() == 0;
        success *= system.evaluateResidual() == 0;
        success *= system.evaluateJacobian() == 0;
        success *= system.size() == static_cast<IdxT>(Utilities::enum_size<Vars>());

        auto* pmech  = system.getSignalConnector(pmech_id);
        success     *= pmech->linked();
        success     *= pmech->getVariableIndex() == static_cast<IdxT>(Vars::PMECH);

        auto missing_output_data = data;
        missing_output_data.devices[0].signal_outputs.clear();

        PhasorDynamics::SystemModel<ScalarT, IdxT> missing_output_system(missing_output_data);
        const auto                                 previous_verbosity = Log::verbosity();
        // Suppress the expected missing-output configuration error below.
        // Use EVERYTHING to inspect the diagnostic.
        Log::setVerbosity(Log::Verbosity::NONE);
        success *= !missing_output_system.verify().passed();
        Log::setVerbosity(previous_verbosity);

        return success.report(__func__);
      }

    private:
      auto makeRegcaData() -> PhasorDynamics::Converter::RegcaData<RealT, IdxT>
      {
        using Params       = PhasorDynamics::Converter::RegcaParameters;
        using InitialValue = PhasorDynamics::Converter::RegcaInitialValues;
        using Buses        = PhasorDynamics::Converter::RegcaBuses;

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

        data.initial_values[InitialValue::ir] = static_cast<RealT>(1.0);

        data.initial_values[InitialValue::ipcmd]   = 1.0;
        data.initial_values[InitialValue::pbranch] = 1.0;
        return data;
      }
    };

  } // namespace Testing
} // namespace GridKit

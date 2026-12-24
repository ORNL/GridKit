#pragma once

#include <limits>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusInfinite.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/Reecb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REECB/ReecbData.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/Repca.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCA/RepcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/Regca.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCA/RegcaData.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC1A/Esdc1aData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPti.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTPTI/GastPtiData.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/GenrouData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/GensalData.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassicalData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Model/Signals/SignalConnector/SignalConnector.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    /// Connection tests for pairs of components that share a signal connector.
    /// Each case checks that the node links both components and that they
    /// agree on its value after initialization. Solver-driven cases live
    /// in @ref PDIntegrationTests.
    template <typename scalar_type, typename index_type>
    class ComponentConnectionTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      ComponentConnectionTests()  = default;
      ~ComponentConnectionTests() = default;

      // The tolerance only absorbs floating-point roundoff.
      static constexpr RealT kTol = std::numeric_limits<RealT>::epsilon();

      /// GENROU and ESDC1A initialize from their own values, and ESDC1A rests
      /// at the field voltage that both share.
      TestOutcome genrouEsdc1a()
      {
        using ExciterParams = PhasorDynamics::Exciter::Esdc1aParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> efd;
        PhasorDynamics::Genrou<ScalarT, IdxT>   machine(PhasorDynamics::GenrouData<RealT, IdxT>{});
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);

        PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT> exciter_data;
        exciter_data.parameters[ExciterParams::Tr] = static_cast<RealT>(0.02);
        exciter_data.parameters[ExciterParams::Tb] = static_cast<RealT>(0.5);

        // The regulator input is an exact 2^-8 above the unit terminal voltage.
        exciter_data.parameters[ExciterParams::Ka]  = static_cast<RealT>(32.0);
        exciter_data.parameters[ExciterParams::Ke]  = static_cast<RealT>(0.125);
        exciter_data.parameters[ExciterParams::UEL] = static_cast<IdxT>(2);

        exciter_data.initial_values[PhasorDynamics::Exciter::Esdc1aInitialValues::efd]  = ONE<RealT>;
        exciter_data.initial_values[PhasorDynamics::Exciter::Esdc1aInitialValues::vref] = static_cast<RealT>(1.00390625);

        PhasorDynamics::Exciter::Esdc1a<ScalarT, IdxT> exciter(exciter_data);
        exciter.getBusPorts().template get<GridKit::PhasorDynamics::Exciter::Esdc1aBuses::bus>().connect(&bus);

        machine.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::efd>().connect(&efd);
        exciter.getPorts().out.template get<PhasorDynamics::Exciter::Esdc1aSignalOutputs::efd>().connect(&efd);

        system.addBus(&bus);
        system.addComponent(&machine);
        system.addComponent(&exciter);

        success *= system.allocate() == 0;
        success *= machine.couplingSize() == 2;
        success *= exciter.couplingSize() == 1;
        success *= &efd.read() == exciter.getCouplingResidual().getData();
        success *= system.couplingSize() == 3;
        success *= efd.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero power the field voltage equals the terminal voltage.
        success *= isEqual(efd.read(), static_cast<ScalarT>(1.0), kTol);

        const auto* residual = exciter.getResidual().getData();
        for (IdxT row = 0; row < exciter.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      /// GENROU and HYGOV initialize from their own values, and HYGOV rests at
      /// the mechanical power that both share. The speed port is left
      /// unattached, so HYGOV reads the exactly zero deviation its
      /// initialization requires.
      TestOutcome genrouHygov()
      {
        using GovernorParams = PhasorDynamics::Governor::HygovParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> pmech;
        PhasorDynamics::Genrou<ScalarT, IdxT>   machine(PhasorDynamics::GenrouData<RealT, IdxT>{});
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);

        PhasorDynamics::Governor::HygovData<RealT, IdxT> governor_data;
        governor_data.parameters[GovernorParams::Trate] = static_cast<RealT>(100.0);
        governor_data.parameters[GovernorParams::Tnp]   = static_cast<RealT>(1.0);

        // A 0.5 gate at the default droop of 0.04 carries the no-load flow.
        governor_data.parameters[GovernorParams::Qnl] = static_cast<RealT>(0.5);

        governor_data.initial_values[PhasorDynamics::Governor::HygovInitialValues::pref] = static_cast<RealT>(0.02);

        PhasorDynamics::Governor::Hygov<ScalarT, IdxT> governor(governor_data);

        machine.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        governor.getPorts().out.template get<PhasorDynamics::Governor::HygovSignalOutputs::pmech>().connect(&pmech);

        system.addBus(&bus);
        system.addComponent(&machine);
        system.addComponent(&governor);

        success *= system.allocate() == 0;
        success *= pmech.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero machine power the mechanical power is zero.
        success *= isEqual(pmech.read(), static_cast<ScalarT>(0.0), kTol);

        const auto* residual = governor.getResidual().getData();
        for (IdxT row = 0; row < governor.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      /// GenClassical and ESDC1A initialize from their own values, and ESDC1A
      /// rests at the field voltage that both share.
      TestOutcome genClassicalEsdc1a()
      {
        using ExciterParams = PhasorDynamics::Exciter::Esdc1aParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> efd;

        PhasorDynamics::GenClassicalData<RealT, IdxT> machine_data;
        PhasorDynamics::GenClassical<ScalarT, IdxT>   machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT> exciter_data;
        exciter_data.parameters[ExciterParams::Tr] = static_cast<RealT>(0.02);
        exciter_data.parameters[ExciterParams::Tb] = static_cast<RealT>(0.5);

        // The regulator input is an exact 2^-8 above the unit terminal voltage.
        exciter_data.parameters[ExciterParams::Ka]  = static_cast<RealT>(32.0);
        exciter_data.parameters[ExciterParams::Ke]  = static_cast<RealT>(0.125);
        exciter_data.parameters[ExciterParams::UEL] = static_cast<IdxT>(2);

        exciter_data.initial_values[PhasorDynamics::Exciter::Esdc1aInitialValues::efd]  = ONE<RealT>;
        exciter_data.initial_values[PhasorDynamics::Exciter::Esdc1aInitialValues::vref] = static_cast<RealT>(1.00390625);

        PhasorDynamics::Exciter::Esdc1a<ScalarT, IdxT> exciter(exciter_data);
        exciter.getBusPorts().template get<GridKit::PhasorDynamics::Exciter::Esdc1aBuses::bus>().connect(&bus);

        machine.getPorts().in.template get<PhasorDynamics::GenClassicalSignalInputs::efd>().connect(&efd);
        exciter.getPorts().out.template get<PhasorDynamics::Exciter::Esdc1aSignalOutputs::efd>().connect(&efd);

        system.addBus(&bus);
        system.addComponent(&machine);
        system.addComponent(&exciter);

        success *= system.allocate() == 0;
        success *= efd.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero power the field voltage equals the terminal voltage.
        success *= isEqual(efd.read(), static_cast<ScalarT>(1.0), kTol);

        const auto* residual = exciter.getResidual().getData();
        for (IdxT row = 0; row < exciter.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      /// GenClassical and HYGOV initialize from their own values, and HYGOV
      /// rests at the mechanical power that both share.
      TestOutcome genClassicalHygov()
      {
        using GovernorParams = PhasorDynamics::Governor::HygovParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> pmech;

        PhasorDynamics::GenClassicalData<RealT, IdxT> machine_data;
        PhasorDynamics::GenClassical<ScalarT, IdxT>   machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        PhasorDynamics::Governor::HygovData<RealT, IdxT> governor_data;
        governor_data.parameters[GovernorParams::Trate] = static_cast<RealT>(100.0);
        governor_data.parameters[GovernorParams::Tnp]   = static_cast<RealT>(1.0);

        // A 0.5 gate at the default droop of 0.04 carries the no-load flow.
        governor_data.parameters[GovernorParams::Qnl] = static_cast<RealT>(0.5);

        governor_data.initial_values[PhasorDynamics::Governor::HygovInitialValues::pref] = static_cast<RealT>(0.02);

        PhasorDynamics::Governor::Hygov<ScalarT, IdxT> governor(governor_data);

        machine.getPorts().in.template get<PhasorDynamics::GenClassicalSignalInputs::pmech>().connect(&pmech);
        governor.getPorts().out.template get<PhasorDynamics::Governor::HygovSignalOutputs::pmech>().connect(&pmech);

        system.addBus(&bus);
        system.addComponent(&machine);
        system.addComponent(&governor);

        success *= system.allocate() == 0;
        success *= pmech.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero machine power the mechanical power is zero.
        success *= isEqual(pmech.read(), static_cast<ScalarT>(0.0), kTol);

        const auto* residual = governor.getResidual().getData();
        for (IdxT row = 0; row < governor.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      /// REGCA and REPCA initialize from their own values, and REPCA rests at
      /// the branch current and power that both share, without a frequency input.
      TestOutcome regcaRepca()
      {
        using ConverterParams       = PhasorDynamics::Converter::RegcaParameters;
        using ConverterInitialValue = PhasorDynamics::Converter::RegcaInitialValues;
        using PlantInitialValue     = PhasorDynamics::Controller::RepcaInitialValues;
        using PlantInternal         = PhasorDynamics::Controller::RepcaInternalVariables;
        using PlantParams           = PhasorDynamics::Controller::RepcaParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> ir;
        Signals::SignalConnector<ScalarT, IdxT> ii;
        Signals::SignalConnector<ScalarT, IdxT> p;
        Signals::SignalConnector<ScalarT, IdxT> q;

        PhasorDynamics::Converter::RegcaData<RealT, IdxT> converter_data;
        converter_data.parameters[ConverterParams::mva]    = static_cast<RealT>(100.0);
        converter_data.parameters[ConverterParams::Tg]     = static_cast<RealT>(0.02);
        converter_data.parameters[ConverterParams::TM]     = static_cast<RealT>(0.02);
        converter_data.parameters[ConverterParams::Rqmax]  = static_cast<RealT>(999.0);
        converter_data.parameters[ConverterParams::Rqmin]  = static_cast<RealT>(-999.0);
        converter_data.parameters[ConverterParams::Rpmax]  = static_cast<RealT>(999.0);
        converter_data.parameters[ConverterParams::sL]     = true;
        converter_data.parameters[ConverterParams::IL1]    = static_cast<RealT>(1.1);
        converter_data.parameters[ConverterParams::VL0]    = static_cast<RealT>(0.4);
        converter_data.parameters[ConverterParams::VL1]    = static_cast<RealT>(0.9);
        converter_data.parameters[ConverterParams::VA0]    = static_cast<RealT>(0.4);
        converter_data.parameters[ConverterParams::VA1]    = static_cast<RealT>(0.9);
        converter_data.parameters[ConverterParams::Vhvmax] = static_cast<RealT>(1.2);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        converter_data.initial_values[ConverterInitialValue::ir] = static_cast<RealT>(0.4);
        converter_data.initial_values[ConverterInitialValue::ii] = -static_cast<RealT>(0.1);

        converter_data.initial_values[ConverterInitialValue::ipcmd] = static_cast<RealT>(0.4);
        converter_data.initial_values[ConverterInitialValue::iqcmd] = static_cast<RealT>(0.1);

        PhasorDynamics::Controller::RepcaData<RealT, IdxT> plant_data;
        plant_data.parameters[PlantParams::mva] = static_cast<RealT>(50.0);
        plant_data.parameters[PlantParams::Tp]  = static_cast<RealT>(0.05);

        plant_data.initial_values[PlantInitialValue::ir]   = static_cast<RealT>(0.4);
        plant_data.initial_values[PlantInitialValue::ii]   = -static_cast<RealT>(0.1);
        plant_data.initial_values[PlantInitialValue::p]    = static_cast<RealT>(0.4);
        plant_data.initial_values[PlantInitialValue::q]    = static_cast<RealT>(0.1);
        plant_data.initial_values[PlantInitialValue::vref] = ONE<RealT>;

        PhasorDynamics::Converter::Regca<ScalarT, IdxT> converter(converter_data);
        converter.getBusPorts().template get<GridKit::PhasorDynamics::Converter::RegcaBuses::bus>().connect(&bus);
        PhasorDynamics::Controller::Repca<ScalarT, IdxT> plant(plant_data);
        plant.getBusPorts().template get<GridKit::PhasorDynamics::Controller::RepcaBuses::bus>().connect(&bus);

        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::ir>().connect(&ir);
        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::ii>().connect(&ii);
        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::pbranch>().connect(&p);
        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::qbranch>().connect(&q);
        plant.getPorts().in.template get<PhasorDynamics::Controller::RepcaSignalInputs::ir>().connect(&ir);
        plant.getPorts().in.template get<PhasorDynamics::Controller::RepcaSignalInputs::ii>().connect(&ii);
        plant.getPorts().in.template get<PhasorDynamics::Controller::RepcaSignalInputs::p>().connect(&p);
        plant.getPorts().in.template get<PhasorDynamics::Controller::RepcaSignalInputs::q>().connect(&q);

        system.addBus(&bus);
        system.addComponent(&converter);
        system.addComponent(&plant);

        success *= system.allocate() == 0;
        success *= ir.linked();
        success *= ii.linked();
        success *= p.linked();
        success *= q.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        success *= isEqual(ir.read(), static_cast<ScalarT>(0.4), kTol);
        success *= isEqual(ii.read(), static_cast<ScalarT>(-0.1), kTol);
        success *= isEqual(p.read(), static_cast<ScalarT>(0.4), kTol);
        success *= isEqual(q.read(), static_cast<ScalarT>(0.1), kTol);

        const auto* state = plant.y().getData();

        success *= isEqual(state[static_cast<size_t>(PlantInternal::PMEAS)],
                           static_cast<ScalarT>(0.8),
                           kTol);
        success *= isEqual(state[static_cast<size_t>(PlantInternal::QMEAS)],
                           static_cast<ScalarT>(0.2),
                           kTol);

        const auto* residual = plant.getResidual().getData();
        for (IdxT row = 0; row < plant.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      /// REGCA and REECB initialize from their own values, and REECB rests at
      /// the current commands and branch powers that both share.
      TestOutcome regcaReecb()
      {
        using ConverterParams        = PhasorDynamics::Converter::RegcaParameters;
        using ConverterInitialValue  = PhasorDynamics::Converter::RegcaInitialValues;
        using ControllerInitialValue = PhasorDynamics::Controller::ReecbInitialValues;
        using ControllerParams       = PhasorDynamics::Controller::ReecbParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        Signals::SignalConnector<ScalarT, IdxT> ipcmd;
        Signals::SignalConnector<ScalarT, IdxT> iqcmd;
        Signals::SignalConnector<ScalarT, IdxT> pe;
        Signals::SignalConnector<ScalarT, IdxT> qgen;

        // The operating point is exactly representable, so the pair rests at
        // an exact steady state.
        PhasorDynamics::Converter::RegcaData<RealT, IdxT> converter_data;
        converter_data.parameters[ConverterParams::mva]    = static_cast<RealT>(100.0);
        converter_data.parameters[ConverterParams::Tg]     = static_cast<RealT>(0.02);
        converter_data.parameters[ConverterParams::TM]     = static_cast<RealT>(0.02);
        converter_data.parameters[ConverterParams::Rqmax]  = static_cast<RealT>(999.0);
        converter_data.parameters[ConverterParams::Rqmin]  = static_cast<RealT>(-999.0);
        converter_data.parameters[ConverterParams::Rpmax]  = static_cast<RealT>(999.0);
        converter_data.parameters[ConverterParams::sL]     = true;
        converter_data.parameters[ConverterParams::IL1]    = static_cast<RealT>(1.1);
        converter_data.parameters[ConverterParams::VL0]    = static_cast<RealT>(0.25);
        converter_data.parameters[ConverterParams::VL1]    = static_cast<RealT>(0.75);
        converter_data.parameters[ConverterParams::VA0]    = static_cast<RealT>(0.25);
        converter_data.parameters[ConverterParams::VA1]    = static_cast<RealT>(0.75);
        converter_data.parameters[ConverterParams::Vhvmax] = static_cast<RealT>(1.5);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        converter_data.initial_values[ConverterInitialValue::ir] = static_cast<RealT>(0.375);
        converter_data.initial_values[ConverterInitialValue::ii] = -static_cast<RealT>(0.0625);

        converter_data.initial_values[ConverterInitialValue::ipcmd] = static_cast<RealT>(0.375);
        converter_data.initial_values[ConverterInitialValue::iqcmd] = static_cast<RealT>(0.0625);

        PhasorDynamics::Converter::Regca<ScalarT, IdxT> converter(converter_data);
        converter.getBusPorts().template get<GridKit::PhasorDynamics::Converter::RegcaBuses::bus>().connect(&bus);

        PhasorDynamics::Controller::ReecbData<RealT, IdxT> controller_data;
        controller_data.parameters[ControllerParams::mva]    = static_cast<RealT>(100.0);
        controller_data.parameters[ControllerParams::Tp]     = static_cast<RealT>(0.02);
        controller_data.parameters[ControllerParams::QFlag]  = true;
        controller_data.parameters[ControllerParams::VFlag]  = true;
        controller_data.parameters[ControllerParams::Pqflag] = true;
        controller_data.parameters[ControllerParams::Imax]   = static_cast<RealT>(0.625);
        controller_data.parameters[ControllerParams::Vmin]   = static_cast<RealT>(0.5);
        controller_data.parameters[ControllerParams::Vmax]   = static_cast<RealT>(1.5);

        controller_data.initial_values[ControllerInitialValue::ipcmd] = static_cast<RealT>(0.375);
        controller_data.initial_values[ControllerInitialValue::iqcmd] = static_cast<RealT>(0.0625);
        controller_data.initial_values[ControllerInitialValue::pe]    = static_cast<RealT>(0.375);
        controller_data.initial_values[ControllerInitialValue::qgen]  = static_cast<RealT>(0.0625);
        controller_data.initial_values[ControllerInitialValue::qext]  = static_cast<RealT>(0.0625);
        controller_data.initial_values[ControllerInitialValue::pref]  = static_cast<RealT>(0.375);

        PhasorDynamics::Controller::Reecb<ScalarT, IdxT> controller(controller_data);
        controller.getBusPorts().template get<GridKit::PhasorDynamics::Controller::ReecbBuses::bus>().connect(&bus);

        controller.getPorts().out.template get<PhasorDynamics::Controller::ReecbSignalOutputs::ipcmd>().connect(&ipcmd);
        controller.getPorts().out.template get<PhasorDynamics::Controller::ReecbSignalOutputs::iqcmd>().connect(&iqcmd);
        converter.getPorts().in.template get<PhasorDynamics::Converter::RegcaSignalInputs::ipcmd>().connect(&ipcmd);
        converter.getPorts().in.template get<PhasorDynamics::Converter::RegcaSignalInputs::iqcmd>().connect(&iqcmd);
        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::pbranch>().connect(&pe);
        converter.getPorts().out.template get<PhasorDynamics::Converter::RegcaSignalOutputs::qbranch>().connect(&qgen);
        controller.getPorts().in.template get<PhasorDynamics::Controller::ReecbSignalInputs::pe>().connect(&pe);
        controller.getPorts().in.template get<PhasorDynamics::Controller::ReecbSignalInputs::qgen>().connect(&qgen);

        system.addBus(&bus);
        system.addComponent(&converter);
        system.addComponent(&controller);

        success       *= system.allocate() == 0;
        success       *= ipcmd.linked() && iqcmd.linked() && pe.linked() && qgen.linked();
        const auto* h  = controller.getCouplingResidual().getData();
        success       *= &ipcmd.read() == h;
        success       *= &iqcmd.read() == h + 1;
        success       *= system.initialize() == 0;
        success       *= system.evaluateResidual() == 0;

        // At unit terminal voltage the shared nodes carry the scheduled powers.
        success *= isEqual(ipcmd.read(), static_cast<ScalarT>(0.375), kTol);
        success *= isEqual(iqcmd.read(), static_cast<ScalarT>(0.0625), kTol);
        success *= isEqual(pe.read(), static_cast<ScalarT>(0.375), kTol);
        success *= isEqual(qgen.read(), static_cast<ScalarT>(0.0625), kTol);

        const auto* residual = controller.getResidual().getData();
        for (IdxT row = 0; row < controller.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }
    };

    /// Production SystemModel wiring tests for GASTPTI and synchronous machines.
    template <typename scalar_type, typename index_type>
    class GastPtiConnectionTests
    {
    public:
      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename PhasorDynamics::Component<ScalarT, IdxT>::RealT;

      GastPtiConnectionTests()  = default;
      ~GastPtiConnectionTests() = default;

      /// Check production GASTPTI signal wiring to GENROU.
      TestOutcome genrouGastPti()
      {
        using namespace PhasorDynamics;

        return checkConnection<Genrou<ScalarT, IdxT>,
                               GenrouInternalVariables::OMEGA,
                               GenrouSignalOutputs::speed,
                               GenrouSignalInputs::pmech>(makeGenrouGastPtiCase(),
                                                          __func__);
      }

      /// Check production GASTPTI signal wiring to GENSAL.
      TestOutcome gensalGastPti()
      {
        using namespace PhasorDynamics;

        return checkConnection<Gensal<ScalarT, IdxT>,
                               GensalInternalVariables::OMEGA,
                               GensalSignalOutputs::speed,
                               GensalSignalInputs::pmech>(makeGensalGastPtiCase(),
                                                          __func__);
      }

      /// Check production GASTPTI signal wiring to GenClassical.
      TestOutcome genClassicalGastPti()
      {
        using namespace PhasorDynamics;

        return checkConnection<GenClassical<ScalarT, IdxT>,
                               GenClassicalInternalVariables::OMEGA,
                               GenClassicalSignalOutputs::speed,
                               GenClassicalSignalInputs::pmech>(makeGenClassicalGastPtiCase(),
                                                                __func__);
      }

    private:
      using SystemDataT = PhasorDynamics::SystemModelData<RealT, IdxT>;
      using SystemT     = PhasorDynamics::SystemModel<ScalarT, IdxT>;
      using GastPtiT    = PhasorDynamics::Governor::GastPti<ScalarT, IdxT>;

      static constexpr IdxT kBusId               = static_cast<IdxT>(17);
      static constexpr IdxT kSpeedSignalId       = static_cast<IdxT>(101);
      static constexpr IdxT kPmechSignalId       = static_cast<IdxT>(102);
      static constexpr IdxT kPrefSignalId        = static_cast<IdxT>(103);
      static constexpr IdxT kMachineComponentId  = static_cast<IdxT>(0);
      static constexpr IdxT kGovernorComponentId = static_cast<IdxT>(1);

      static constexpr RealT kSystemBaseVa         = static_cast<RealT>(100.0e6);
      static constexpr RealT kMachineBaseMva       = static_cast<RealT>(100.0);
      static constexpr RealT kTurbineRatingMw      = static_cast<RealT>(100.0);
      static constexpr RealT kInitialActivePower   = static_cast<RealT>(0.4);
      static constexpr RealT kInitialReactivePower = static_cast<RealT>(0.05);

      template <typename MachineT,
                auto speed_state_variable,
                auto speed_port_variable,
                auto pmech_port_variable>
      TestOutcome checkConnection(const SystemDataT& data, const char* test_name)
      {
        using namespace PhasorDynamics::Governor;

        TestStatus success = true;
        SystemT    system(data);

        success *= system.allocate() == 0;

        auto* machine  = dynamic_cast<MachineT*>(system.getComponent(kMachineComponentId));
        auto* governor = dynamic_cast<GastPtiT*>(system.getComponent(kGovernorComponentId));
        auto* speed    = system.getSignalConnector(kSpeedSignalId);
        auto* pmech    = system.getSignalConnector(kPmechSignalId);
        auto* pref     = system.getSignalConnector(kPrefSignalId);

        if (machine == nullptr || governor == nullptr || speed == nullptr
            || pmech == nullptr || pref == nullptr)
        {
          success = false;
          return success.report(test_name);
        }

        const bool signals_linked  = speed->linked() && pmech->linked() && pref->linked();
        success                   *= signals_linked;
        if (!signals_linked)
        {
          return success.report(test_name);
        }

        auto& machine_ports  = machine->getPorts();
        auto& governor_ports = governor->getPorts();

        const bool ports_connected =
            machine_ports.out.template get<speed_port_variable>().connected()
            && machine_ports.in.template get<pmech_port_variable>().connected()
            && governor_ports.in.template get<GastPtiSignalInputs::speed>().connected()
            && governor_ports.in.template get<GastPtiSignalInputs::pref>().connected()
            && governor_ports.out.template get<GastPtiSignalOutputs::pmech>().connected();
        success *= ports_connected;
        if (!ports_connected)
        {
          return success.report(test_name);
        }

        const IdxT speed_index = speed->getVariableIndex();
        const IdxT pmech_index = pmech->getVariableIndex();
        const IdxT pref_index  = pref->getVariableIndex();

        success *= speed_index != pmech_index;
        success *= speed_index
                   == machine->getVariableIndex(static_cast<IdxT>(speed_state_variable));
        success *= speed_index
                   == governor_ports.in.template get<GastPtiSignalInputs::speed>()
                          .signalVariableIndex();
        success *= pmech_index
                   == machine_ports.in.template get<pmech_port_variable>()
                          .signalVariableIndex();
        success *= pmech_index >= system.size();
        success *= pmech_index != INVALID_INDEX<IdxT>;
        success *= &pmech->read() == governor->getCouplingResidual().getData();
        success *= pref_index == INVALID_INDEX<IdxT>;
        success *= pref_index
                   == governor_ports.in.template get<GastPtiSignalInputs::pref>()
                          .signalVariableIndex();

        // The machine was added first. It must see the new turbine power
        // in the same residual evaluation, including its Jacobian column.
        success                       *= system.initialize() == 0;
        success                       *= system.evaluateResidual() == 0;
        const auto flow                = static_cast<IdxT>(GastPtiInternalVariables::XFLOW);
        const auto omega               = static_cast<IdxT>(speed_state_variable);
        const auto power               = pmech->read();
        const auto initial             = machine->getResidual().getData()[omega];
        governor->y().getData()[flow] += 0.125;
        governor->y().setDataUpdated();
        success          *= system.evaluateResidual() == 0;
        success          *= isEqual(pmech->read(), power + 0.125);
        const auto delta  = machine->getResidual().getData()[omega] - initial;
        success          *= delta < 0.0;
#ifdef GRIDKIT_ENABLE_ENZYME
        success         *= system.evaluateJacobian() == 0;
        const auto  jac  = MapFromCsr(system.getCsrJacobian());
        const auto& row  = jac.at(machine->getResidualIndex(omega));
        const auto  col  = governor->getVariableIndex(flow);
        success         *= row.contains(col) && isEqual(row.at(col), delta / 0.125);
#endif

        return success.report(test_name);
      }

      static SystemDataT makeGastPtiCase()
      {
        using namespace PhasorDynamics;
        using namespace PhasorDynamics::Governor;

        SystemDataT data;
        data.va_base = kSystemBaseVa;

        auto& bus    = data.bus.emplace_back();
        bus.bus_id   = kBusId;
        bus.bus_type = BusData<RealT, IdxT>::BusType::SLACK;

        bus.initial_values[BusInitialValues::Vr] = ONE<RealT>;
        bus.initial_values[BusInitialValues::Vi] = ZERO<RealT>;

        data.signal = {{"Machine Speed Deviation", kSpeedSignalId},
                       {"Mechanical Power", kPmechSignalId},
                       {"Active Power Reference", kPrefSignalId}};

        auto governor = data.add(PhasorDynamics::Governor::GASTPTI_MANIFEST, "governor");
        governor.set(GastPtiSignalInputs::speed, kSpeedSignalId);
        governor.set(GastPtiSignalInputs::pref, kPrefSignalId);
        governor.set(GastPtiSignalOutputs::pmech, kPmechSignalId);
        governor.set(GastPtiParameters::Trate, kTurbineRatingMw);

        auto source = data.add(PhasorDynamics::CONSTANT_SIGNAL_SOURCE_MANIFEST, "source");
        source.set(ConstantSignalSourceSignalOutputs::sr, kPrefSignalId);
        source.set(ConstantSignalSourceParameters::Sr, ZERO<RealT>);

        return data;
      }

      static SystemDataT makeGenrouGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto machine = data.add(PhasorDynamics::GENROU_MANIFEST, "machine");
        machine.set(GenrouBuses::bus, kBusId);
        machine.set(GenrouSignalOutputs::speed, kSpeedSignalId);
        machine.set(GenrouSignalInputs::pmech, kPmechSignalId);
        machine.set(GenrouParameters::H, RealT{3.0});
        machine.set(GenrouParameters::D, ZERO<RealT>);
        machine.set(GenrouParameters::Ra, ZERO<RealT>);
        machine.set(GenrouParameters::Tdop, RealT{7.0});
        machine.set(GenrouParameters::Tdopp, RealT{0.04});
        machine.set(GenrouParameters::Tqop, RealT{0.75});
        machine.set(GenrouParameters::Tqopp, RealT{0.05});
        machine.set(GenrouParameters::Xd, RealT{2.1});
        machine.set(GenrouParameters::Xdp, RealT{0.2});
        machine.set(GenrouParameters::Xdpp, RealT{0.18});
        machine.set(GenrouParameters::Xq, RealT{0.5});
        machine.set(GenrouParameters::Xqp, RealT{0.5});
        machine.set(GenrouParameters::Xqpp, RealT{0.18});
        machine.set(GenrouParameters::Xl, RealT{0.15});
        machine.set(GenrouParameters::S10, ZERO<RealT>);
        machine.set(GenrouParameters::S12, ZERO<RealT>);
        machine.set(GenrouParameters::mva, kMachineBaseMva);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.set(GenrouInitialValues::ir, kInitialActivePower);
        machine.set(GenrouInitialValues::ii, -kInitialReactivePower);

        return data;
      }

      static SystemDataT makeGensalGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto machine = data.add(PhasorDynamics::GENSAL_MANIFEST, "machine");
        machine.set(GensalBuses::bus, kBusId);
        machine.set(GensalSignalOutputs::speed, kSpeedSignalId);
        machine.set(GensalSignalInputs::pmech, kPmechSignalId);
        machine.set(GensalParameters::mva, kMachineBaseMva);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.set(GensalInitialValues::ir, kInitialActivePower);
        machine.set(GensalInitialValues::ii, -kInitialReactivePower);

        return data;
      }

      static SystemDataT makeGenClassicalGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto machine = data.add(PhasorDynamics::GENCLASSICAL_MANIFEST, "machine");
        machine.set(GenClassicalBuses::bus, kBusId);
        machine.set(GenClassicalSignalOutputs::speed, kSpeedSignalId);
        machine.set(GenClassicalSignalInputs::pmech, kPmechSignalId);
        machine.set(GenClassicalParameters::mva, kMachineBaseMva);

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.set(GenClassicalInitialValues::ir, kInitialActivePower);
        machine.set(GenClassicalInitialValues::ii, -kInitialReactivePower);

        return data;
      }
    };

  } // namespace Testing
} // namespace GridKit

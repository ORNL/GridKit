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
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/Hygov.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/HYGOV/HygovData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENROU/Genrou.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GENSAL/Gensal.hpp>
#include <GridKit/Model/PhasorDynamics/SynchronousMachine/GenClassical/GenClassical.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    /// Connection tests for pairs of components that share a signal node.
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

      TestOutcome genrouEsdc1a()
      {
        using ExciterParams = PhasorDynamics::Exciter::Esdc1aParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> efd;
        PhasorDynamics::GenrouData<RealT, IdxT>   machine_data;
        using MachineIV             = typename decltype(machine_data)::InitialValues;
        machine_data.initial_values = {
            {MachineIV::ir, 0.0},
            {MachineIV::ii, 0.0},
            {MachineIV::pmech, 0.0},
            {MachineIV::efd, 1.0},
            {MachineIV::speed, 0.0},
        };
        PhasorDynamics::Genrou<ScalarT, IdxT> machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);

        PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT> exciter_data;
        using ExciterIV             = typename decltype(exciter_data)::InitialValues;
        exciter_data.initial_values = {
            {ExciterIV::efd, 1.0},
            {ExciterIV::speed, 0.0},
            {ExciterIV::vs, 0.0},
            {ExciterIV::vuel, -0.4},
            {ExciterIV::vref, 1.0025},
        };
        exciter_data.parameters[ExciterParams::Tr] = static_cast<RealT>(0.02);
        exciter_data.parameters[ExciterParams::Tb] = static_cast<RealT>(0.5);

        PhasorDynamics::Exciter::Esdc1a<ScalarT, IdxT> exciter(exciter_data);
        exciter.getBusPorts().template get<GridKit::PhasorDynamics::Exciter::Esdc1aBuses::bus>().connect(&bus);

        machine.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::efd>().connect(&efd);
        exciter.getPorts().out.template get<PhasorDynamics::Exciter::Esdc1aSignalOutputs::efd>().connect(&efd);

        system.addBus(&bus);
        system.addComponent(&exciter);
        system.addComponent(&machine);

        success *= system.allocate() == 0;
        success *= efd.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero power the required field voltage equals the terminal voltage.
        success *= isEqual(efd.read(), static_cast<ScalarT>(1.0), kTol);

        const auto* residual = exciter.getResidual().getData();
        for (IdxT row = 0; row < exciter.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      TestOutcome genrouHygov()
      {
        using GovernorParams = PhasorDynamics::Governor::HygovParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> pmech;
        PhasorDynamics::GenrouData<RealT, IdxT>   machine_data;
        using MachineIV             = typename decltype(machine_data)::InitialValues;
        machine_data.initial_values = {
            {MachineIV::ir, 0.0},
            {MachineIV::ii, 0.0},
            {MachineIV::pmech, 0.0},
            {MachineIV::efd, 1.0},
            {MachineIV::speed, 0.0},
        };
        PhasorDynamics::Genrou<ScalarT, IdxT> machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenrouBuses::bus>().connect(&bus);

        PhasorDynamics::Governor::HygovData<RealT, IdxT> governor_data;
        using GovernorIV             = typename decltype(governor_data)::InitialValues;
        governor_data.initial_values = {
            {GovernorIV::pmech, 0.0},
            {GovernorIV::speed, 0.0},
            {GovernorIV::paux, 0.0},
            {GovernorIV::pref, 0.0019999989759614616},
        };
        governor_data.parameters[GovernorParams::Trate] = static_cast<RealT>(100.0);
        governor_data.parameters[GovernorParams::Tnp]   = static_cast<RealT>(1.0);

        PhasorDynamics::Governor::Hygov<ScalarT, IdxT> governor(governor_data);

        machine.getPorts().in.template get<PhasorDynamics::GenrouSignalInputs::pmech>().connect(&pmech);
        governor.getPorts().out.template get<PhasorDynamics::Governor::HygovSignalOutputs::pmech>().connect(&pmech);

        system.addBus(&bus);
        system.addComponent(&governor);
        system.addComponent(&machine);

        success *= system.allocate() == 0;
        success *= pmech.linked();
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

        // At zero machine power the required mechanical power is zero.
        success *= isEqual(pmech.read(), static_cast<ScalarT>(0.0), kTol);

        const auto* residual = governor.getResidual().getData();
        for (IdxT row = 0; row < governor.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      TestOutcome genClassicalEsdc1a()
      {
        using ExciterParams = PhasorDynamics::Exciter::Esdc1aParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> efd;

        PhasorDynamics::GenClassicalData<RealT, IdxT> machine_data;
        using MachineIV             = typename decltype(machine_data)::InitialValues;
        machine_data.initial_values = {
            {MachineIV::ir, 0.0},
            {MachineIV::ii, 0.0},
            {MachineIV::pmech, 0.0},
            {MachineIV::efd, 1.0},
            {MachineIV::speed, 0.0},
        };
        PhasorDynamics::GenClassical<ScalarT, IdxT> machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        PhasorDynamics::Exciter::Esdc1aData<RealT, IdxT> exciter_data;
        using ExciterIV             = typename decltype(exciter_data)::InitialValues;
        exciter_data.initial_values = {
            {ExciterIV::efd, 1.0},
            {ExciterIV::speed, 0.0},
            {ExciterIV::vs, 0.0},
            {ExciterIV::vuel, -0.4},
            {ExciterIV::vref, 1.0025},
        };
        exciter_data.parameters[ExciterParams::Tr] = static_cast<RealT>(0.02);
        exciter_data.parameters[ExciterParams::Tb] = static_cast<RealT>(0.5);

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

        // At zero power the required field voltage equals the terminal voltage.
        success *= isEqual(efd.read(), static_cast<ScalarT>(1.0), kTol);

        const auto* residual = exciter.getResidual().getData();
        for (IdxT row = 0; row < exciter.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      TestOutcome genClassicalHygov()
      {
        using GovernorParams = PhasorDynamics::Governor::HygovParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> pmech;

        PhasorDynamics::GenClassicalData<RealT, IdxT> machine_data;
        using MachineIV             = typename decltype(machine_data)::InitialValues;
        machine_data.initial_values = {
            {MachineIV::ir, 0.0},
            {MachineIV::ii, 0.0},
            {MachineIV::pmech, 0.0},
            {MachineIV::efd, 1.0},
            {MachineIV::speed, 0.0},
        };
        PhasorDynamics::GenClassical<ScalarT, IdxT> machine(machine_data);
        machine.getBusPorts().template get<GridKit::PhasorDynamics::GenClassicalBuses::bus>().connect(&bus);

        PhasorDynamics::Governor::HygovData<RealT, IdxT> governor_data;
        using GovernorIV             = typename decltype(governor_data)::InitialValues;
        governor_data.initial_values = {
            {GovernorIV::pmech, 0.0},
            {GovernorIV::speed, 0.0},
            {GovernorIV::paux, 0.0},
            {GovernorIV::pref, 0.0019999989759614616},
        };
        governor_data.parameters[GovernorParams::Trate] = static_cast<RealT>(100.0);
        governor_data.parameters[GovernorParams::Tnp]   = static_cast<RealT>(1.0);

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

        // At zero machine power the required mechanical power is zero.
        success *= isEqual(pmech.read(), static_cast<ScalarT>(0.0), kTol);

        const auto* residual = governor.getResidual().getData();
        for (IdxT row = 0; row < governor.size(); ++row)
        {
          success *= isEqual(residual[row], static_cast<ScalarT>(0.0), kTol);
        }

        return success.report(__func__);
      }

      TestOutcome regcaRepca()
      {
        using ConverterParams       = PhasorDynamics::Converter::RegcaParameters;
        using ConverterInitialValue = PhasorDynamics::Converter::RegcaInitialValues;
        using PlantInternal         = PhasorDynamics::Controller::RepcaInternalVariables;
        using PlantParams           = PhasorDynamics::Controller::RepcaParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> ir;
        PhasorDynamics::SignalNode<ScalarT, IdxT> ii;
        PhasorDynamics::SignalNode<ScalarT, IdxT> p;
        PhasorDynamics::SignalNode<ScalarT, IdxT> q;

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
        converter_data.initial_values[ConverterInitialValue::ir]      = static_cast<RealT>(0.4);
        converter_data.initial_values[ConverterInitialValue::ii]      = -static_cast<RealT>(0.1);
        converter_data.initial_values[ConverterInitialValue::ipcmd]   = 0.40000000000012587;
        converter_data.initial_values[ConverterInitialValue::iqcmd]   = 0.1;
        converter_data.initial_values[ConverterInitialValue::pbranch] = 0.4;
        converter_data.initial_values[ConverterInitialValue::qbranch] = 0.1;

        PhasorDynamics::Controller::RepcaData<RealT, IdxT> plant_data;
        using PlantIV             = typename decltype(plant_data)::InitialValues;
        plant_data.initial_values = {
            {PlantIV::ir, 0.4},
            {PlantIV::ii, -0.1},
            {PlantIV::p, 0.4},
            {PlantIV::q, 0.1},
            {PlantIV::vref, 1.0},
            {PlantIV::pref, 0.4},
            {PlantIV::qref, 0.1},
            {PlantIV::freq, 1.0},
            {PlantIV::freqref, 1.0},
            {PlantIV::qext, 0.0},
            {PlantIV::pext, 0.0},
        };
        plant_data.parameters[PlantParams::mva] = static_cast<RealT>(50.0);
        plant_data.parameters[PlantParams::Tp]  = static_cast<RealT>(0.05);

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

      TestOutcome regcaReecb()
      {
        using ConverterParams       = PhasorDynamics::Converter::RegcaParameters;
        using ConverterInitialValue = PhasorDynamics::Converter::RegcaInitialValues;
        using ControllerParams      = PhasorDynamics::Controller::ReecbParameters;

        TestStatus success = true;

        PhasorDynamics::SystemModel<ScalarT, IdxT> system;
        PhasorDynamics::BusInfinite<ScalarT, IdxT> bus(
            static_cast<ScalarT>(1.0),
            static_cast<ScalarT>(0.0));
        PhasorDynamics::SignalNode<ScalarT, IdxT> ipcmd;
        PhasorDynamics::SignalNode<ScalarT, IdxT> iqcmd;
        PhasorDynamics::SignalNode<ScalarT, IdxT> pe;
        PhasorDynamics::SignalNode<ScalarT, IdxT> qgen;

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
        converter_data.initial_values[ConverterInitialValue::ir]      = static_cast<RealT>(0.375);
        converter_data.initial_values[ConverterInitialValue::ii]      = -static_cast<RealT>(0.0625);
        converter_data.initial_values[ConverterInitialValue::ipcmd]   = 0.375;
        converter_data.initial_values[ConverterInitialValue::iqcmd]   = 0.0625;
        converter_data.initial_values[ConverterInitialValue::pbranch] = 0.375;
        converter_data.initial_values[ConverterInitialValue::qbranch] = 0.0625;

        PhasorDynamics::Converter::Regca<ScalarT, IdxT> converter(converter_data);
        converter.getBusPorts().template get<GridKit::PhasorDynamics::Converter::RegcaBuses::bus>().connect(&bus);

        PhasorDynamics::Controller::ReecbData<RealT, IdxT> controller_data;
        using ControllerIV             = typename decltype(controller_data)::InitialValues;
        controller_data.initial_values = {
            {ControllerIV::pe, 0.375},
            {ControllerIV::qgen, 0.0625},
            {ControllerIV::qext, 0.0625},
            {ControllerIV::pref, 0.375},
            {ControllerIV::pfaref, 0.0},
            {ControllerIV::ipcmd, 0.375},
            {ControllerIV::iqcmd, 0.0625},
        };
        controller_data.parameters[ControllerParams::mva]    = static_cast<RealT>(100.0);
        controller_data.parameters[ControllerParams::Tp]     = static_cast<RealT>(0.02);
        controller_data.parameters[ControllerParams::QFlag]  = true;
        controller_data.parameters[ControllerParams::VFlag]  = true;
        controller_data.parameters[ControllerParams::Pqflag] = true;
        controller_data.parameters[ControllerParams::Imax]   = static_cast<RealT>(0.625);
        controller_data.parameters[ControllerParams::Vmin]   = static_cast<RealT>(0.5);
        controller_data.parameters[ControllerParams::Vmax]   = static_cast<RealT>(1.5);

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

        success *= system.allocate() == 0;
        success *= ipcmd.linked() && iqcmd.linked() && pe.linked() && qgen.linked();
        success *= ipcmd.getVariableIndex()
                   == controller.getVariableIndex(
                       static_cast<IdxT>(PhasorDynamics::Controller::ReecbInternalVariables::IPCMD));
        success *= iqcmd.getVariableIndex()
                   == controller.getVariableIndex(
                       static_cast<IdxT>(PhasorDynamics::Controller::ReecbInternalVariables::IQCMD));
        success *= system.initialize() == 0;
        success *= system.evaluateResidual() == 0;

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
        auto* speed    = system.getSignalNode(kSpeedSignalId);
        auto* pmech    = system.getSignalNode(kPmechSignalId);
        auto* pref     = system.getSignalNode(kPrefSignalId);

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
        success *= pmech_index
                   == governor->getVariableIndex(
                       static_cast<IdxT>(GastPtiInternalVariables::PMECH));
        success *= pref_index
                   == governor_ports.in.template get<GastPtiSignalInputs::pref>()
                          .signalVariableIndex();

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

        auto& governor                                       = data.gastpti.emplace_back();
        governor.signal_inputs[GastPtiSignalInputs::speed]   = kSpeedSignalId;
        governor.signal_inputs[GastPtiSignalInputs::pref]    = kPrefSignalId;
        governor.signal_outputs[GastPtiSignalOutputs::pmech] = kPmechSignalId;
        governor.parameters[GastPtiParameters::Trate]        = kTurbineRatingMw;
        governor.initial_values[GastPtiInitialValues::speed] = 0.0;
        governor.initial_values[GastPtiInitialValues::pref]  = kInitialActivePower;
        governor.initial_values[GastPtiInitialValues::pmech] = kInitialActivePower;

        auto& source                                                 = data.constant_source.emplace_back();
        source.signal_outputs[ConstantSignalSourceSignalOutputs::sr] = kPrefSignalId;
        source.parameters[ConstantSignalSourceParameters::Sr]        = kInitialActivePower;

        return data;
      }

      static SystemDataT makeGenrouGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto& machine                                      = data.genrou.emplace_back();
        machine.buses[GenrouBuses::bus]                    = kBusId;
        machine.signal_outputs[GenrouSignalOutputs::speed] = kSpeedSignalId;
        machine.signal_inputs[GenrouSignalInputs::pmech]   = kPmechSignalId;
        machine.parameters[GenrouParameters::H]            = RealT{3.0};
        machine.parameters[GenrouParameters::D]            = ZERO<RealT>;
        machine.parameters[GenrouParameters::Ra]           = ZERO<RealT>;
        machine.parameters[GenrouParameters::Tdop]         = RealT{7.0};
        machine.parameters[GenrouParameters::Tdopp]        = RealT{0.04};
        machine.parameters[GenrouParameters::Tqop]         = RealT{0.75};
        machine.parameters[GenrouParameters::Tqopp]        = RealT{0.05};
        machine.parameters[GenrouParameters::Xd]           = RealT{2.1};
        machine.parameters[GenrouParameters::Xdp]          = RealT{0.2};
        machine.parameters[GenrouParameters::Xdpp]         = RealT{0.18};
        machine.parameters[GenrouParameters::Xq]           = RealT{0.5};
        machine.parameters[GenrouParameters::Xqp]          = RealT{0.5};
        machine.parameters[GenrouParameters::Xqpp]         = RealT{0.18};
        machine.parameters[GenrouParameters::Xl]           = RealT{0.15};
        machine.parameters[GenrouParameters::S10]          = ZERO<RealT>;
        machine.parameters[GenrouParameters::S12]          = ZERO<RealT>;
        machine.parameters[GenrouParameters::mva]          = kMachineBaseMva;

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.initial_values[GenrouInitialValues::ir]    = kInitialActivePower;
        machine.initial_values[GenrouInitialValues::ii]    = -kInitialReactivePower;
        machine.initial_values[GenrouInitialValues::efd]   = 1.245415806100902;
        machine.initial_values[GenrouInitialValues::pmech] = kInitialActivePower;
        machine.initial_values[GenrouInitialValues::speed] = 0.0;

        return data;
      }

      static SystemDataT makeGensalGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto& machine                                      = data.gensal.emplace_back();
        machine.buses[GensalBuses::bus]                    = kBusId;
        machine.signal_outputs[GensalSignalOutputs::speed] = kSpeedSignalId;
        machine.signal_inputs[GensalSignalInputs::pmech]   = kPmechSignalId;
        machine.parameters[GensalParameters::mva]          = kMachineBaseMva;

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.initial_values[GensalInitialValues::ir]    = kInitialActivePower;
        machine.initial_values[GensalInitialValues::ii]    = -kInitialReactivePower;
        machine.initial_values[GensalInitialValues::efd]   = 1.245415806100902;
        machine.initial_values[GensalInitialValues::pmech] = kInitialActivePower;
        machine.initial_values[GensalInitialValues::speed] = 0.0;

        return data;
      }

      static SystemDataT makeGenClassicalGastPtiCase()
      {
        using namespace PhasorDynamics;

        auto data = makeGastPtiCase();

        auto& machine                                            = data.genclassical.emplace_back();
        machine.buses[GenClassicalBuses::bus]                    = kBusId;
        machine.signal_outputs[GenClassicalSignalOutputs::speed] = kSpeedSignalId;
        machine.signal_inputs[GenClassicalSignalInputs::pmech]   = kPmechSignalId;
        machine.parameters[GenClassicalParameters::mva]          = kMachineBaseMva;

        // The bus is at 1 + j0, where the terminal current is P - jQ.
        machine.initial_values[GenClassicalInitialValues::ir]    = kInitialActivePower;
        machine.initial_values[GenClassicalInitialValues::ii]    = -kInitialReactivePower;
        machine.initial_values[GenClassicalInitialValues::efd]   = 1.0131633629380803;
        machine.initial_values[GenClassicalInitialValues::pmech] = kInitialActivePower;
        machine.initial_values[GenClassicalInitialValues::speed] = 0.0;

        return data;
      }
    };

  } // namespace Testing
} // namespace GridKit

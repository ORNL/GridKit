#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <iostream>

#include <GridKit/Definitions.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit::Testing
{
  /// Exercise the actual Type 3 and Type 4 signal loops with their terminal buses.
  class WindTests
  {
    using Data           = PhasorDynamics::SystemModelData<double, size_t>;
    using System         = PhasorDynamics::SystemModel<double, size_t>;
    using Tracked        = PhasorDynamics::SystemModel<DependencyTracking::Variable, size_t>;
    using AeroData       = Data::AerodynamicsDataT;
    using Reece          = PhasorDynamics::Controller::ReeceInternalVariables;
    using Repce          = PhasorDynamics::Controller::RepceInternalVariables;
    using Regcb          = PhasorDynamics::Converter::RegcbInternalVariables;
    using PlantParameter = PhasorDynamics::Controller::RepceParameters;
    using PlantValue     = PhasorDynamics::Controller::RepceInitialValues;
    Data data_;

    static constexpr size_t index(auto key)
    {
      return static_cast<size_t>(key);
    }

  public:
    explicit WindTests(const std::filesystem::path& dir)
    {
      auto grid = PhasorDynamics::parseSystemModelData(dir / "ACTIVSg2000.case.json");
      PhasorDynamics::applyState(dir / "ACTIVSg2000.state.json", grid);
      data_.regcb        = grid.regcb;
      data_.reece        = grid.reece;
      data_.repce        = grid.repce;
      data_.aerodynamics = grid.aerodynamics;
      for (const auto& rotor : data_.aerodynamics)
      {
        const auto id           = rotor.signal_inputs.at(AeroData::SignalInputs::windspeed);
        const auto v            = std::get<double>(rotor.initial_values.at(AeroData::InitialValues::windspeed));
        data_.signal_inputs[id] = [v](double)
        { return v; };
      }
      data_.wtgara  = grid.wtgara;
      data_.wtgta   = grid.wtgta;
      data_.wtgtb   = grid.wtgtb;
      data_.wtgptb  = grid.wtgptb;
      data_.wtgtrqa = grid.wtgtrqa;
      data_.signal  = grid.signal;
      for (const auto& bus : grid.bus)
        if (bus.bus_id == 1050 || bus.bus_id == 7310)
        {
          data_.bus.push_back(bus);
          for (const auto& pmu : grid.pmu)
            if (pmu.buses.at(Data::PmuDataT::Buses::bus) == bus.bus_id)
              data_.pmu.push_back(pmu);
        }
    }

    TestOutcome equilibrium()
    {
      TestStatus success = true;
      System     system(data_);
      success *= system.allocate() == 0;
      success *= system.initialize() == 0;
      success *= system.evaluateResidual() == 0;
      success *= system.numComponents() == 27;
      success *= system.rootCount() == 40;
      // The network has been removed, so the first four rows are the injected currents.
      for (size_t i = 4; i < system.size(); ++i)
        success *= std::abs(system.getResidual().getData()[i]) < 1e-9;
      for (const auto& terminal : data_.bus)
      {
        auto*  bus = system.getBus(terminal.bus_id);
        double ir = 0, ii = 0;
        for (const auto& device : data_.regcb)
        {
          if (device.buses.at(Data::RegcbDataT::Buses::bus) != terminal.bus_id)
            continue;
          const auto* y  = system.getComponent(device.label())->y().getData();
          ir            += y[index(Regcb::IR)];
          ii            += y[index(Regcb::II)];
          success       *= std::abs(y[index(Regcb::PBR)] - bus->Vr() * y[index(Regcb::IR)] - bus->Vi() * y[index(Regcb::II)]) < 1e-12;
          success       *= std::abs(y[index(Regcb::QBR)] - bus->Vi() * y[index(Regcb::IR)] + bus->Vr() * y[index(Regcb::II)]) < 1e-12;
        }
        success *= std::abs(bus->Ir() - ir) < 1e-12;
        success *= std::abs(bus->Ii() - ii) < 1e-12;
      }

      using Pitch           = PhasorDynamics::Wind::WtgptbInternalVariables;
      auto*      pitch      = system.getComponent(data_.wtgptb.front().label());
      auto*      aero       = system.getComponent(data_.wtgara.front().label());
      auto&      theta      = pitch->y().getData()[index(Pitch::THETA)];
      const auto reference  = theta;
      theta                += 1;
      system.evaluateResidual();
      success *= std::abs(aero->getResidual().getData()[0] + 0.007 * theta) < 1e-12;
      success *= system.initialize() == 0;
      success *= theta == reference;
      return success.report(__func__);
    }

    TestOutcome frequency()
    {
      TestStatus success = true;
      System     system(data_);
      success *= system.allocate() == 0;
      success *= system.initialize() == 0;
      for (const auto& pmu : data_.pmu)
      {
        auto* meter  = system.getComponent(pmu.label());
        auto& freq   = meter->y().getData()[index(PhasorDynamics::Measurement::PmuInternalVariables::FREQ)];
        success     *= freq == 1.0;
        freq         = 0.999;
        system.evaluateResidual();
        for (const auto& plant : data_.repce)
        {
          const bool local  = plant.buses.at(Data::RepceDataT::Buses::bus) == pmu.buses.at(Data::PmuDataT::Buses::bus);
          const auto rate   = system.getComponent(plant.label())->getResidual().getData()[index(Repce::FMEAS)];
          success          *= local ? rate < 0.0 : std::abs(rate) < 1e-12;
        }
        freq = 1.0;
      }
      return success.report(__func__);
    }

    TestOutcome windLimits()
    {
      using Pitch                  = PhasorDynamics::Wind::WtgptbInternalVariables;
      auto  fixture                = data_;
      auto& params                 = fixture.repce.front().parameters;
      params[PlantParameter::Tpfr] = 1.;
      params[PlantParameter::Tsfr] = 1.;
      params[PlantParameter::Ddn]  = 10.;
      params[PlantParameter::Dup1] = 5.;
      System     system(fixture);
      TestStatus success  = true;
      success            *= system.allocate() == 0;
      success            *= system.initialize() == 0;

      auto*       plant = system.getComponent(fixture.repce.front().label());
      auto&       freq  = plant->y().getData()[index(Repce::FMEAS)];
      const auto* f     = plant->getResidual().getData();
      for (double deviation : {-0.00059, 0.00059})
      {
        freq = 1. + deviation;
        system.evaluateResidual();
        success *= f[index(Repce::PF1)] == 0. && f[index(Repce::PF2)] == 0.;
      }
      freq = 1.001;
      system.evaluateResidual();
      success *= std::abs(f[index(Repce::PF1)] + 0.004) < 1e-12;
      freq     = 0.996;
      system.evaluateResidual();
      success *= std::abs(f[index(Repce::PF1)] - 0.068) < 1e-12;
      success *= std::abs(f[index(Repce::PF2)] - 0.005) < 1e-12;
      freq     = 0.94;
      system.evaluateResidual();
      success *= std::abs(f[index(Repce::PF1)] - 1.) < 1e-12;

      auto*       pitch = system.getComponent(fixture.wtgptb.front().label());
      auto*       y     = pitch->y().getData();
      const auto* rate  = pitch->getResidual().getData();
      for (double stop : {0., 30.})
      {
        const double direction  = stop == 0. ? -1. : 1.;
        y[index(Pitch::THETA)]  = stop;
        y[index(Pitch::THETAW)] = stop;
        y[index(Pitch::THETAC)] = direction;
        system.evaluateResidual();
        success                 *= rate[index(Pitch::THETA)] == 0.;
        y[index(Pitch::THETAC)]  = -direction;
        system.evaluateResidual();
        success *= std::abs(rate[index(Pitch::THETA)] + direction / 0.3) < 1e-12;
      }
      return success.report(__func__);
    }

    TestOutcome windSpeed()
    {
      TestStatus       success = true;
      auto             fixture = data_;
      const auto&      west    = fixture.aerodynamics.front();
      const auto&      east    = fixture.aerodynamics.back();
      const auto       signal  = west.signal_inputs.at(AeroData::SignalInputs::windspeed);
      const std::array speeds{10., 11., 0., 25.};
      fixture.signal_inputs[signal] = [speeds](double t)
      { return speeds.at(static_cast<size_t>(t)); };
      System system(fixture);
      success                *= system.allocate() == 0;
      success                *= system.initialize() == 0;
      auto*            model  = system.getComponent(west.label());
      auto*            other  = system.getComponent(east.label());
      const double     power  = model->y().getData()[0];
      // The west rotor produces 10.82785 MW at 11 m/s with pitch and speed held fixed.
      const std::array expected{power, 0.10827849822586749, 0., 0.};
      for (size_t i : {1u, 2u, 3u, 0u})
      {
        system.updateTime(static_cast<double>(i), 0.);
        success *= system.evaluateResidual() == 0;
        success *= std::abs(model->getResidual().getData()[0] + power - expected[i]) < 1e-12;
        success *= std::abs(other->getResidual().getData()[0]) < 1e-12;
      }
      success *= system.initialize() == 0;
      return success.report(__func__);
    }

    TestOutcome validation()
    {
      TestStatus success                                    = true;
      auto       rotor                                      = data_.aerodynamics.front();
      using Aerodynamics                                    = PhasorDynamics::Wind::Aerodynamics<double, size_t>;
      rotor.parameters[AeroData::Parameters::radius]        = 0.;
      success                                              *= !Aerodynamics(rotor).verify().passed();
      rotor                                                 = data_.aerodynamics.front();
      rotor.parameters[AeroData::Parameters::turbines]      = size_t{0};
      success                                              *= !Aerodynamics(rotor).verify().passed();
      rotor                                                 = data_.aerodynamics.front();
      rotor.initial_values[AeroData::InitialValues::pmech]  = 0.;
      Aerodynamics inconsistent(rotor);
      inconsistent.allocate();
      success                                            *= inconsistent.initialize() != 0;
      auto shaft                                          = data_.wtgta.front();
      shaft.parameters[Data::WtgtaDataT::Parameters::Ht]  = 0.0;
      PhasorDynamics::Wind::Wtgta<double, size_t> invalid(shaft);
      success                                               *= !invalid.verify().passed();
      auto torque                                            = data_.wtgtrqa.front();
      torque.parameters[Data::WtgtrqaDataT::Parameters::P3]  = 0.3;
      PhasorDynamics::Wind::Wtgtrqa<double, size_t> unordered(torque);
      success                                *= !unordered.verify().passed();
      auto plant                              = data_.repce.front();
      plant.parameters[PlantParameter::mva3]  = 1.0;
      bool rejected                           = false;
      try
      {
        PhasorDynamics::Controller::Repce<double, size_t> missing(plant);
      }
      catch (const std::invalid_argument&)
      {
        rejected = true;
      }
      success *= rejected;
      return success.report(__func__);
    }

    TestOutcome activeCurrent()
    {
      TestStatus success = true;
      for (double ke : {0.0, 0.25})
      {
        auto  fixture                                       = data_;
        auto& device                                        = fixture.reece.front();
        device.parameters[Data::ReeceDataT::Parameters::Ke] = ke;
        System system(fixture);
        success                *= system.allocate() == 0;
        success                *= system.initialize() == 0;
        auto* control           = system.getComponent(device.label());
        auto* y                 = control->y().getData();
        y[index(Reece::IPCMD)]  = 0.0;
        y[index(Reece::VMEAS)]  = 1.0;
        for (double order : {0.0, 0.001, -0.001})
        {
          y[index(Reece::PORD)]  = order;
          success               *= system.evaluateResidual() == 0;
          const double expected  = ke == 0.0 ? std::max(order, 0.0) : order;
          success               *= std::abs(control->getResidual().getData()[index(Reece::IPCMD)] - expected) < 1e-12;
        }
      }
      return success.report(__func__);
    }

    TestOutcome rideThrough()
    {
      TestStatus success = true;
      System     system(data_);
      system.allocate();
      system.initialize();
      auto*       control = system.getComponent(data_.reece.front().label());
      auto*       plant   = system.getComponent(data_.repce.front().label());
      const auto* f       = control->getResidual().getData();
      auto&       v       = control->y().getData()[index(Reece::VMEAS)];
      v                   = 0.05;
      std::array<double, 7> roots{};
      control->evaluateRoots(roots.data());
      success *= roots[0] < 0 && roots[2] < 0;
      system.evaluateResidual();
      success         *= f[index(Reece::SDIP)] == 0 && f[index(Reece::SBLK)] == 0;
      const int dip[]  = {-1, 0, -1, 0, 0, 0, 0};
      control->handleRoots(dip);
      plant->handleRoots(dip);
      system.evaluateResidual();
      success *= f[index(Reece::SDIP)] == 1 && f[index(Reece::SBLK)] == 1;
      success *= plant->getResidual().getData()[index(Repce::SFRZ)] == 1;
      v        = 1.0;
      system.updateTime(1.0, 0.0);
      const int recovery[] = {1, 0, 1, 0, 0, 0, 0};
      control->handleRoots(recovery);
      plant->handleRoots(recovery);
      system.updateTime(1.025, 0.0);
      control->evaluateRoots(roots.data());
      system.evaluateResidual();
      success *= f[index(Reece::SDIP)] == 0 && f[index(Reece::SBLK)] == 1;
      success *= std::abs(roots[6] + 0.025) < 1e-12;
      system.updateTime(1.05, 0.0);
      const int expired[] = {0, 0, 0, 0, 1, 0, 1};
      control->handleRoots(expired);
      const int thaw[] = {0, 0, 1};
      plant->handleRoots(thaw);
      system.evaluateResidual();
      success *= f[index(Reece::SBLK)] == 0;
      success *= plant->getResidual().getData()[index(Repce::SFRZ)] == 0;
      return success.report(__func__);
    }

    TestOutcome participation()
    {
      TestStatus success = true;
      auto       fixture = data_;
      auto&      plant   = fixture.repce.front();
      auto&      params  = plant.parameters;
      auto&      state   = plant.initial_values;
      using Output       = Data::RepceDataT::SignalOutputs;
      for (auto key : {Output::pext, Output::qext})
      {
        auto& out                                                = plant.signal_outputs;
        out[key == Output::pext ? Output::pext1 : Output::qext1] = out.at(key);
        out.erase(key);
      }
      using V           = PlantValue;
      using P           = PlantParameter;
      state[V::online1] = state.at(V::online);
      state.erase(V::online);
      state[V::pext1] = state.at(V::pext);
      state.erase(V::pext);
      state[V::qext1] = state.at(V::qext);
      state.erase(V::qext);
      state[V::online2]  = 1.;
      state[V::pext2]    = 0.;
      state[V::qext2]    = 0.;
      params[P::mva2]    = params.at(P::mva1);
      params[P::Kz2]     = 0.5;
      params[P::nshunt]  = 1.;
      params[P::Qdn1]    = -2.;
      params[P::Qdn2]    = -4.;
      params[P::Qup1]    = 2.;
      params[P::Qup2]    = 4.;
      params[P::Tdelay1] = 0.5;
      params[P::Tdelay2] = 0.25;
      state[V::qinv]     = 0.05;
      state[V::shunt1]   = 0.;
      System system(fixture);
      system.allocate();
      system.initialize();
      auto*        model                        = system.getComponent(plant.label());
      const size_t second                       = Utilities::enum_size<Repce>();
      const auto*  f                            = model->getResidual().getData();
      model->y().getData()[index(Repce::PCMD)] += 0.01;
      system.evaluateResidual();
      const auto order  = 0.01 * 2 * std::get<double>(params.at(P::mva1)) / 100;
      success          *= std::abs(f[index(Repce::PEXT)] - 2 * order / 0.003) < 1e-10;
      success          *= std::abs(f[second + 1] - order / 0.003) < 1e-10;
      std::array<double, 8> roots{};
      model->evaluateRoots(roots.data());
      success             *= std::abs(roots.back() + 0.25) < 1e-12;
      const int breaker[]  = {0, 0, 0, 0, 0, 0, 0, 1};
      system.updateTime(0.25, 0);
      model->handleRoots(breaker);
      model->evaluateRoots(roots.data());
      success *= std::abs(roots.back() + 0.05) < 1e-12;
      system.updateTime(0.30, 0);
      model->handleRoots(breaker);
      system.evaluateResidual();
      success *= f[second + 2] == 1;
      return success.report(__func__);
    }

    TestOutcome derivatives()
    {
      TestStatus       success = true;
      constexpr double alpha   = 1.7;
      System           system(data_);
      Tracked          reference(data_);
      const auto       prepare = [&](auto& model)
      {
        model.allocate();
        model.initialize();
        model.updateTime(0., alpha);
        for (size_t i = 0; i < model.size(); ++i)
        {
          model.y().getData()[i] += 0.0001 * std::sin(static_cast<double>(i) + 1);
        }
        model.evaluateResidual();
      };
      prepare(system);
      prepare(reference);
      reference.evaluateJacobian();
      auto tracked = MapFromCsr(reference.getCsrJacobian());
#ifdef GRIDKIT_ENABLE_ENZYME
      system.evaluateJacobian();
      auto enzyme = MapFromCsr(system.getCsrJacobian());
#endif
      constexpr double    h = 1e-7;
      std::vector<double> plus(system.size());
      for (size_t j = 0; j < system.size(); ++j)
      {
        auto&      y        = system.y().getData()[j];
        auto&      yp       = system.yp().getData()[j];
        const auto original = y;
        y                   = original + h;
        yp                  = alpha * h;
        system.evaluateResidual();
        std::copy_n(system.getResidual().getData(), system.size(), plus.begin());
        y  = original - h;
        yp = -alpha * h;
        system.evaluateResidual();
        for (size_t i = 0; i < system.size(); ++i)
        {
          const auto fd    = (plus[i] - system.getResidual().getData()[i]) / (2 * h);
          const auto match = [&](double value)
          { return std::abs(value - fd) < 2e-6 * (1 + std::abs(fd)); };
          bool ok = match(tracked[i][j]);
#ifdef GRIDKIT_ENABLE_ENZYME
          ok = ok && match(enzyme[i][j]);
#endif
          if (!ok)
          {
            std::cerr << "Wind Jacobian at (" << i << ", " << j << ") finite difference " << fd << " tracked " << tracked[i][j];
#ifdef GRIDKIT_ENABLE_ENZYME
            std::cerr << " Enzyme " << enzyme[i][j];
#endif
            std::cerr << '\n';
          }
          success *= ok;
        }
        y  = original;
        yp = 0.;
      }
      return success.report(__func__);
    }
  };
} // namespace GridKit::Testing

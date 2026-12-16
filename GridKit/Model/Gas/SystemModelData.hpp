#pragma once

#include <filesystem>
#include <istream>
#include <vector>

#include <GridKit/Model/Gas/Compressor/CompressorData.hpp>
#include <GridKit/Model/Gas/Injection/InjectionData.hpp>
#include <GridKit/Model/Gas/Junction/JunctionData.hpp>
#include <GridKit/Model/Gas/Pipe/PipeData.hpp>
#include <GridKit/Model/Gas/Reservoir/ReservoirData.hpp>
#include <GridKit/Model/Gas/TradingHub/TradingHubData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/ConstantSignalSourceData.hpp>

namespace GridKit::Gas
{
  template <typename real_type = double, typename index_type = size_t>
  struct SystemModelData
  {
    using RealT = real_type;
    using IdxT  = index_type;

    RealT pressure_base{};  ///< Pa
    RealT mass_flow_base{}; ///< kg/s

    std::vector<ReservoirData<RealT, IdxT>>  reservoir;
    std::vector<JunctionData<RealT, IdxT>>   junction;
    std::vector<TradingHubData<RealT, IdxT>> trading_hub;
    std::vector<CompressorData<RealT, IdxT>> compressor;
    std::vector<InjectionData<RealT, IdxT>>  injection;
    std::vector<PipeData<RealT, IdxT>>       pipe;

    std::vector<PhasorDynamics::ConstantSignalSourceData<RealT, IdxT>> constant_source;
    std::vector<PhasorDynamics::SignalNodeData<RealT, IdxT>>           signal;
  };

  template <typename Visit, typename System>
  void visitDeviceData(Visit&& visit, System& system)
  {
    visit(RESERVOIR_MANIFEST, system.reservoir);
    visit(JUNCTION_MANIFEST, system.junction);
    visit(TRADING_HUB_MANIFEST, system.trading_hub);
    visit(COMPRESSOR_MANIFEST, system.compressor);
    visit(PIPE_MANIFEST, system.pipe);
    visit(INJECTION_MANIFEST, system.injection);
    visit(PhasorDynamics::CONSTANT_SIGNAL_SOURCE_MANIFEST, system.constant_source);
  }

  SystemModelData<> parseSystemModelData(std::istream& stream);
  SystemModelData<> parseSystemModelData(const std::filesystem::path& file);
  void              applyState(const std::filesystem::path& file, SystemModelData<>& data);
} // namespace GridKit::Gas

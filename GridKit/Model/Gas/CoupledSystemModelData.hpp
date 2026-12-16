#pragma once

#include <optional>

#include <GridKit/Model/Gas/SystemModelData.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>

namespace GridKit::Gas
{
  /// Both networks use the same signal IDs.
  struct CoupledSystemModelData
  {
    PhasorDynamics::SystemModelData<> electrical;
    std::optional<SystemModelData<>>  gas;
  };

  CoupledSystemModelData parseCoupledSystemModelData(const std::filesystem::path& file);
  void                   applyState(const std::filesystem::path& file, CoupledSystemModelData& data);
} // namespace GridKit::Gas

/**
 * @file CaseReader.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Reader of an EMT case and its state in groups of buses and devices.
 */

#pragma once

#include <filesystem>
#include <memory>

#include <GridKit/Model/EMT/SystemModelData.hpp>

namespace GridKit::EMT
{
  /// Read all buses, then devices, one bounded group at a time.
  class CaseReader
  {
  public:
    using DataT = SystemModelData<>;
    CaseReader(const std::filesystem::path& case_file, const std::filesystem::path& state_file);
    ~CaseReader();

    DataT header() const;
    bool  readBuses(DataT& group);
    bool  read(DataT& group);

  private:
    struct Input;
    std::unique_ptr<Input> input_;
  };
} // namespace GridKit::EMT

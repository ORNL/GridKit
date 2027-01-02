#include <chrono>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <future>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "AnalysisUtilities.hpp"

using Clock = std::chrono::high_resolution_clock;
using Dur   = std::chrono::duration<double>;

using Log = GridKit::Utilities::Logger;

using namespace GridKit::PhasorDynamics;
using namespace GridKit::Testing;

void collectFaultBuses(const SystemModelData<>& system, std::vector<std::size_t>& buses)
{
  using BusType = SystemModelData<>::BusDataT::BusType;

  if (!system.subsystems.empty())
  {
    for (const auto& subsystem : system.subsystems)
    {
      collectFaultBuses(subsystem, buses);
    }
    return;
  }

  for (const auto& bus : system.bus)
  {
    if (bus.bus_type == BusType::DEFAULT)
    {
      buses.push_back(bus.bus_id);
    }
  }
}

TestStatus singleFaultStudy(std::size_t fault_id, std::size_t bus_id, StudyData study_data)
{
  using EventType = SystemEvent::Type;

  // Retarget fault events while preserving branch-switching events
  for (auto& event : study_data.events)
  {
    if (event.type == EventType::FAULT_ON || event.type == EventType::FAULT_OFF)
    {
      event.bus = bus_id;
    }
  }

  // Make distinct output files
  if (!study_data.output_file.empty())
  {
    const auto path         = study_data.output_file;
    auto       file_name    = path.stem();
    file_name              += "_" + std::to_string(fault_id);
    file_name              += path.extension();
    study_data.output_file  = path.parent_path() / file_name;
  }

  try
  {
    return runSimulation(study_data);
  }
  catch (const std::exception& error)
  {
    Log::warning() << "Study failed for bus " << bus_id
                   << ": " << error.what() << '\n';
    return {false};
  }
}

void runStudySerial(const StudyData& study_data, const std::vector<std::size_t>& buses, std::vector<TestStatus>& stat_vec)
{
  for (std::size_t i = 0; i < buses.size(); ++i)
  {
    auto stat   = singleFaultStudy(i, buses[i], study_data);
    stat_vec[i] = stat;
  }
}

#ifdef GRIDKIT_ENABLE_THREADS
void runStudyAsync(const StudyData& study_data, const std::vector<std::size_t>& buses, std::vector<TestStatus>& stat_vec)
{
  auto n_faults = buses.size();

  std::vector<std::future<TestStatus>> futures;
  futures.reserve(n_faults);
  for (std::size_t i = 0; i < n_faults; ++i)
  {
    futures.emplace_back(
        std::async(std::launch::async, singleFaultStudy, i, buses[i], study_data));
  }

  for (std::size_t i = 0; i < n_faults; ++i)
  {
    auto stat   = futures[i].get();
    stat_vec[i] = stat;
  }
}
#endif

#ifdef _OPENMP
void runStudyOpenMP(const StudyData& study_data, const std::vector<std::size_t>& buses, std::vector<TestStatus>& stat_vec)
{
  auto n_faults = buses.size();
#pragma omp parallel for
  for (std::size_t i = 0; i < n_faults; ++i)
  {
    auto stat   = singleFaultStudy(i, buses[i], study_data);
    stat_vec[i] = stat;
  }
}
#endif

int runApplication(int argc, const char* argv[])
{
  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  // Study file
  checkCommandLine(argc, "ContingencyAnalysis");
  auto study_data          = parseStudyData(argv[1]);
  study_data.print_results = false;

  const auto start = Clock::now();

  std::vector<std::size_t> buses;
  collectFaultBuses(study_data.model_data, buses);
  if (buses.empty())
  {
    throw std::invalid_argument("No internal bus with a fault input");
  }
  std::vector<TestStatus> stat_vec(buses.size(), true);

  // Use std::async if threads are available (so far, std::async has out-performed OpenMP)
  // Otherwise, use OpenMP if available
  // Fall back to serial if neither threads or OpenMP are available
#if defined(GRIDKIT_ENABLE_THREADS)
  runStudyAsync(study_data, buses, stat_vec);
#elif defined(_OPENMP)
  runStudyOpenMP(study_data, buses, stat_vec);
#else
  runStudySerial(study_data, buses, stat_vec);
#endif

  const auto stop = Clock::now();
  const auto dur  = std::chrono::duration<double>(stop - start);
  Log::summary() << "Complete in " << dur << "\n";

  TestStatus  status;
  std::size_t num_failed = 0;
  for (std::size_t i = 0; i < stat_vec.size(); ++i)
  {
    status *= stat_vec[i];
    if (!stat_vec[i])
    {
      num_failed++;
      Log::error() << "Study failed for bus " << buses[i] << '\n';
    }
  }

  Log::summary() << "Contingency analysis ran " << stat_vec.size()
                 << " fault studies to t = " << study_data.tmax
                 << ", " << num_failed << " failed\n";
  if (study_data.output_file.empty() || study_data.reference_file.empty())
  {
    Log::summary() << "The solutions were not compared to a reference\n";
  }

  return status.get();
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "ContingencyAnalysis failed: " << error.what() << '\n';
  }

  return 1;
}

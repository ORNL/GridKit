#include <cstddef>
#include <exception>

#include <GridKit/Model/PhasorDynamics/Partition/PartitionData.hpp>
#include <GridKit/Model/PhasorDynamics/Partition/PartitionPlacement.hpp>

#include "AnalysisUtilities.hpp"

using namespace GridKit::PhasorDynamics;

int runApplication(int argc, const char* argv[])
{
  // Print summaries, such as the run time, without lowering a higher verbosity
  Log::raiseVerbosity(Log::SUMMARY);

  // Study file
  checkCommandLine(argc, "DynamicSimulation");
  auto study = parseStudyData(argv[1]);

  // Split the case into subsystems by the partition file, if any
  if (!study.partition_file.empty())
  {
    const auto partition = parsePartitionData(study.partition_file);
    study.model_data =
        PartitionPlacement<double, std::size_t>::apply(study.model_data, partition);
  }

  return runSimulation(study).get();
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "DynamicSimulation failed: " << error.what() << '\n';
  }

  return 1;
}

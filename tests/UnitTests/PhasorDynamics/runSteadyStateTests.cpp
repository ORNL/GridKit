#include <filesystem>

#include "SteadyStateTests.hpp"

int main(int argc, const char* argv[])
{
  GridKit::Testing::TestingResults   result;
  GridKit::Testing::SteadyStateTests test;

  result += test.quantities();
  result += test.derivatives();

  // Directories with tracked states
  for (int i = 1; i < argc; ++i)
  {
    for (const auto& entry : std::filesystem::recursive_directory_iterator(argv[i]))
    {
      if (entry.path().filename().string().ends_with(".state.json"))
      {
        result += test.feasibility(entry.path());
      }
    }
  }

  return result.summary();
}

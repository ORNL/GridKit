/**
 * @file runLoadPQTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT constant-power load tests.
 */

#include "LoadPQTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::LoadPQTests    test;

  result += test.residual();
  result += test.sinusoidalState();

  return result.summary();
}

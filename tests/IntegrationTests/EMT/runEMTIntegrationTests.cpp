/**
 * @file runEMTIntegrationTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT integration tests.
 */

#include "EMTIntegrationTests.hpp"

int main()
{
  GridKit::Testing::TestingResults      result;
  GridKit::Testing::EMTIntegrationTests test;

  result += test.switchOpensAtCurrentZero();
  result += test.distributedReflections();
  result += test.distributedPulse();
  result += test.distributedSinusoid();

  return result.summary();
}

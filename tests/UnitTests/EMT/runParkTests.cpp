/**
 * @file runParkTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT Park transform tests.
 */

#include "ParkTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ParkTests      test;

  result += test.residual();
  result += test.sinusoidalState();

  return result.summary();
}

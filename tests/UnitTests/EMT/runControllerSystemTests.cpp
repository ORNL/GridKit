/**
 * @file runControllerSystemTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT machine control tests.
 */

#include "ControllerSystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults        result;
  GridKit::Testing::ControllerSystemTests test;

  result += test.machineControls();
  result += test.machineExcitation();
  result += test.sinusoidalMachineControls();

  return result.summary();
}

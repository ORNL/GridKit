/**
 * @file runControllerSystemTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT machine and plant control tests.
 */

#include "ControllerSystemTests.hpp"

int main()
{
  GridKit::Testing::TestingResults        result;
  GridKit::Testing::ControllerSystemTests test;

  result += test.machineControls();
  result += test.machineExcitation();
  result += test.sinusoidalMachineControls();
  result += test.sinusoidalPlantControls();

  return result.summary();
}

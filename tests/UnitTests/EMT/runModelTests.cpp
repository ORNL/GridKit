/**
 * @file runModelTests.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Runs the EMT model tests.
 */

#include "ModelTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::ModelTests     test;

  result += test.loadZ();
  result += test.loadRLC();
  result += test.invalidLoadRLC();
  result += test.conjugatePoles();
  result += test.sinusoidalState();
  result += test.invalidVectorFit();
  result += test.invalidInput();
  result += test.absoluteTolerances();
  result += test.differentialVariables();
  result += test.monitors();
  result += test.operatorDevice();
  result += test.unconnectedInput();
  result += test.variableReference();
  result += test.outputReference();
  result += test.layout();
  result += test.voltageSource();
  result += test.sinusoidalVoltageSource();
  result += test.lineLumped();
  result += test.bundledLineLumped();
  result += test.sinusoidalLineLumped();
  result += test.invalidLineLumped();
  result += test.closedSwitch();
  result += test.openSwitch();
  result += test.switchWaitsForZero();
  result += test.sharedCommand();
  result += test.invalidCommand();
  result += test.sinusoidalSwitch();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.pmu();
  result += test.pmuReference();
  result += test.sinusoidalPmu();
  result += test.machine();
  result += test.machineIronLoss();
  result += test.transformer();
  result += test.machineCurrentReference();
  result += test.pll();
  result += test.pllFrequencyReference();
  result += test.sinusoidalPll();
#endif

  return result.summary();
}

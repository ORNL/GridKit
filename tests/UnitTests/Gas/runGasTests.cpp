#include "GasTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::GasTests       test;

  result += test.reservoir();
  result += test.pipe();
  result += test.pipeInitialization();
  result += test.pipeDefaultDensity();
  result += test.pipeTerminal();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.pipeJacobian();
#endif

  return result.summary();
}

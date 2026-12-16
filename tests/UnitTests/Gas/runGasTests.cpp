#include "GasTests.hpp"

int main()
{
  GridKit::Testing::TestingResults result;
  GridKit::Testing::GasTests       test;

  result += test.reservoir();
  result += test.junction();
  result += test.pipe();
  result += test.pipeInitialization();
#ifdef GRIDKIT_ENABLE_ENZYME
  result += test.pipeJacobian();
#endif

  return result.summary();
}

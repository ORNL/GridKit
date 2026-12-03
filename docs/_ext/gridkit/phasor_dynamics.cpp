#include <iostream>

#include <GridKit/Model/PhasorDynamics/ComponentDataJSONParser.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>

int main()
{
  using namespace GridKit::PhasorDynamics;

  json manifests = json::array();
  ComponentLibrary<>::forEach([&](auto, auto, const auto& manifest)
                              { manifests.push_back(manifest); });
  std::cout << manifests.dump() << '\n';
}

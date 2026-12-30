
#include <iomanip>
#include <iostream>

#include <GridKit/Model/PowerElectronics/Node.hpp>
#include <GridKit/Testing/TestHelpers.hpp>
#include <GridKit/Testing/Testing.hpp>

namespace GridKit
{
  namespace Testing
  {
    template <typename scalar_type, typename index_type>
    class NodeTests
    {
    private:
      using ScalarT = scalar_type;
      using IdxT    = index_type;

    public:
      NodeTests()  = default;
      ~NodeTests() = default;

      /// Constructor, allocation, and initialization checks
      TestOutcome constructor()
      {
        TestStatus success = true;

        ScalarT V{1.0};

        PowerElectronics::Node<ScalarT, IdxT>* node = nullptr;

        // Default construct
        node = new PowerElectronics::Node<ScalarT, IdxT>();
        node->allocate();
        node->initialize();
        success *= isEqual(node->V(), static_cast<ScalarT>(0));
        success *= isEqual(node->I(), static_cast<ScalarT>(0));
        delete node;

        // Construct with initial voltage
        node = new PowerElectronics::Node<ScalarT, IdxT>(V);
        node->allocate();
        node->initialize();
        success *= isEqual(node->V(), V);
        success *= isEqual(node->I(), static_cast<ScalarT>(0));

        delete node;

        node = nullptr;

        return success.report(__func__);
      }

      /// Accessor method tests
      TestOutcome residual()
      {
        TestStatus success = true;

        ScalarT V{1.0};
        ScalarT I{1.0};

        PowerElectronics::Node<ScalarT, IdxT> node(V);
        node.allocate();
        node.initialize();
        success *= isEqual(node.V(), V);

        node.I()  = I;
        success  *= isEqual(node.I(), I);

        node.evaluateResidual();
        success *= isEqual(node.I(), 0.0);

        return success.report(__func__);
      }
    };

  } // namespace Testing
} // namespace GridKit

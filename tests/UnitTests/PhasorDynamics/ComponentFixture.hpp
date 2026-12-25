#pragma once

#include <array>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorController.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Testing/Tokenizer.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace Testing
  {
    /// Relative error allowed in component tests. A model may start this far from rest.
    inline constexpr double COMPONENT_TOLERANCE = 100.0 * std::numeric_limits<double>::epsilon();

    /// Compare a value with its expected value, and print both when they differ.
    inline bool matches(std::string_view label, double actual, double expected)
    {
      const bool equal = isEqual(actual, expected, COMPONENT_TOLERANCE);
      if (!equal)
      {
        std::cout << label << " is " << actual << ", expected " << expected << '\n';
      }
      return equal;
    }

    /**
     * @brief One component with a source at every signal input and a bus at every terminal.
     *
     * The component is bound as in SystemModel. The system vector is
     * `[internal variables | signal inputs | Vr, Vi of each bus]`.
     */
    template <template <typename, typename> class model_type,
              template <typename, typename> class data_type,
              typename scalar_type>
    class ComponentFixture
    {
    public:
      using ScalarT  = scalar_type;
      using IdxT     = size_t;
      using DataT    = data_type<double, IdxT>;
      using ModelT   = model_type<ScalarT, IdxT>;
      using InputsT  = typename DataT::SignalInputs;
      using OutputsT = typename DataT::SignalOutputs;
      using BusesT   = typename DataT::Buses;
      using ParamsT  = typename DataT::Parameters;

      /// Inputs listed in `open` are left unconnected.
      explicit ComponentFixture(const DataT& data, const std::set<InputsT>& open = {})
        : model_(data),
          data_(data),
          inputs_begin_(model_.size()),
          buses_begin_(inputs_begin_ + NUM_INPUTS),
          size_(buses_begin_ + 2 * NUM_BUSES)
      {
        for (auto* vector : {&y_, &yp_, &f_, &abs_tol_})
        {
          vector->resize(size_);
          vector->setToZero();
        }

        // Components without signals have no getPorts().
        if constexpr (NUM_INPUTS + NUM_OUTPUTS > 0)
        {
          for (size_t k = 0; k < NUM_INPUTS; ++k)
          {
            input_indices_[k] = inputs_begin_ + k;
            inputs_[k].link(&y_.getData()[inputs_begin_ + k], &input_indices_[k]);
            if (!open.contains(static_cast<InputsT>(k)))
            {
              model_.getPorts().in[static_cast<InputsT>(k)].connect(&inputs_[k]);
            }
          }
          for (size_t k = 0; k < NUM_OUTPUTS; ++k)
          {
            model_.getPorts().out[static_cast<OutputsT>(k)].connect(&outputs_[k]);
          }
        }

        // Components without terminals have no getBusPorts().
        if constexpr (NUM_BUSES > 0)
        {
          for (size_t k = 0; k < NUM_BUSES; ++k)
          {
            const size_t offset = buses_begin_ + 2 * k;
            buses_[k].bind(y_, yp_, f_, abs_tol_, offset);
            buses_[k].allocate();
            for (size_t j = 0; j < 2; ++j)
            {
              buses_[k].setVariableIndex(j, offset + j);
              buses_[k].setResidualIndex(j, offset + j);
            }
            buses_[k].Vr() = 1.0;
            model_.getBusPorts()[static_cast<BusesT>(k)].connect(&buses_[k]);
          }
        }

        model_.bind(y_, yp_, f_, abs_tol_, 0);
        model_.allocate();
      }

      ComponentFixture(const ComponentFixture&)            = delete;
      ComponentFixture& operator=(const ComponentFixture&) = delete;

      /// The model does not accept the data with this parameter value.
      static bool rejects(DataT data, ParamsT parameter, double value)
      {
        data.parameters[parameter] = value;
        return configurationRejected([&]()
                                     { return ComponentFixture(data).model().verify(); });
      }

      ModelT& model()
      {
        return model_;
      }

      /// Verify the component, give each signal its initial value from the data, and initialize.
      int initialize()
      {
        const auto checks = model_.verify();
        for (const auto& error : checks.errors())
        {
          Utilities::Logger::error() << error << '\n';
        }
        if (!checks.passed() || model_.setSignalIndices() != 0)
        {
          return 1;
        }

        for (const auto& [key, value] : data_.initial_values)
        {
          const auto* real   = std::get_if<double>(&value);
          const auto  input  = Utilities::enum_cast<InputsT>(Utilities::enum_name(key));
          const auto  output = Utilities::enum_cast<OutputsT>(Utilities::enum_name(key));
          if (real != nullptr && input)
          {
            signal(*input) = *real;
          }
          if (real != nullptr && output)
          {
            outputs_[static_cast<size_t>(*output)].init(static_cast<ScalarT>(*real));
          }
        }
        return model_.initialize();
      }

      int evaluateResidual()
      {
        f_.setToZero();
        return model_.evaluateResidual();
      }

      /// Initialize, then check that every residual and derivative is zero.
      bool startsAtRest()
      {
        bool rest = initialize() == 0 && evaluateResidual() == 0;
        for (size_t row = 0; row < model_.size(); ++row)
        {
          if (!isEqual(f(row), 0.0, COMPONENT_TOLERANCE) || yp(row) != 0.0)
          {
            std::cout << "row " << row << " is not at rest: f = " << f(row)
                      << ", yp = " << yp(row) << '\n';
            rest = false;
          }
        }
        return rest;
      }

      /// Number of entries in the system vector
      size_t size() const
      {
        return size_;
      }

      /// Entry of the system vector, by index or by internal variable
      template <typename KeyT>
      ScalarT& y(KeyT key)
      {
        return y_.getData()[static_cast<size_t>(key)];
      }

      template <typename KeyT>
      ScalarT& yp(KeyT key)
      {
        return yp_.getData()[static_cast<size_t>(key)];
      }

      template <typename KeyT>
      ScalarT& f(KeyT key)
      {
        return f_.getData()[static_cast<size_t>(key)];
      }

      ScalarT& signal(InputsT input)
      {
        return y(inputs_begin_ + static_cast<size_t>(input));
      }

      PhasorDynamics::Bus<ScalarT, IdxT>& bus(BusesT bus)
      {
        return buses_[static_cast<size_t>(bus)];
      }

      /// Values of the monitored variables, in the order of their enumeration
      std::vector<double> monitoredValues()
      {
        double                                    time = 0.0;
        std::stringstream                         output;
        Model::VariableMonitorController<ScalarT> monitor(time);
        monitor.addMonitor(model_.getMonitor());
        monitor.addSink({Model::VariableMonitorFormat::CSV}, output);
        monitor.start();
        monitor.print();
        monitor.stop();

        std::string line;
        std::getline(output, line); // names
        std::getline(output, line);
        auto values = Tokenizer<double>(line, ',')();
        values.erase(values.begin()); // time
        return values;
      }

    private:
      static constexpr size_t NUM_INPUTS  = Utilities::enum_size<InputsT>();
      static constexpr size_t NUM_OUTPUTS = Utilities::enum_size<OutputsT>();
      static constexpr size_t NUM_BUSES   = Utilities::enum_size<BusesT>();

      ModelT model_;
      DataT  data_;
      size_t inputs_begin_;
      size_t buses_begin_;
      size_t size_;

      LinearAlgebra::Vector<ScalarT, IdxT> y_;
      LinearAlgebra::Vector<ScalarT, IdxT> yp_;
      LinearAlgebra::Vector<ScalarT, IdxT> f_;
      LinearAlgebra::Vector<ScalarT, IdxT> abs_tol_;

      std::array<PhasorDynamics::SignalNode<ScalarT, IdxT>, NUM_INPUTS>  inputs_;
      std::array<IdxT, NUM_INPUTS>                                       input_indices_;
      std::array<PhasorDynamics::SignalNode<ScalarT, IdxT>, NUM_OUTPUTS> outputs_;
      std::array<PhasorDynamics::Bus<ScalarT, IdxT>, NUM_BUSES>          buses_;
    };
  } // namespace Testing
} // namespace GridKit

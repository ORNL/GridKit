#pragma once

#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <string>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentLibrary.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModel.hpp>
#include <GridKit/Model/PhasorDynamics/SystemModelData.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Compares and times system Jacobians from Enzyme and DependencyTracking.
     */
    template <class ScalarT, typename IdxT>
    class SystemJacobianTests
    {
    private:
      using RealT      = ScalarT;
      using ClockT     = std::chrono::steady_clock;
      using DurationT  = std::chrono::duration<double, std::micro>;
      using JacobianT  = std::vector<DependencyTracking::Variable::DependencyMap>;
      using ModelDataT = PhasorDynamics::SystemModelData<RealT, IdxT>;

      /// Number of timed evaluations after setup and warm-up
      int num_evaluations_;

      // Timing table, one entry per case (times in microseconds per call, setup once)
      std::vector<std::string> case_names_;
      std::vector<IdxT>        sizes_;
      std::vector<IdxT>        enzyme_nnz_;
      std::vector<double>      enzyme_setup_;
      std::vector<double>      enzyme_residual_;
      std::vector<double>      enzyme_jacobian_;
      std::vector<IdxT>        dependency_tracking_nnz_;
      std::vector<double>      dependency_tracking_setup_;
      std::vector<double>      dependency_tracking_residual_;
      std::vector<double>      dependency_tracking_jacobian_;

    public:
      explicit SystemJacobianTests(int num_evaluations)
        : num_evaluations_(num_evaluations)
      {
      }

      /**
       * @brief Checks the system Jacobian of the case in `case_file`.
       */
      TestOutcome jacobian(const std::filesystem::path& case_file)
      {
        TestStatus success = true;

        // Looser than the component tests' 10 * eps, for the Math::antiwindup terms
        auto tol = 10000 * std::numeric_limits<RealT>::epsilon();

        const std::string case_name = case_file.stem().stem().string();

        // Timing table entry, filled by EnzymeJacobian() and DependencyTrackingJacobian()
        case_names_.push_back(case_name);
        sizes_.push_back(0);
        enzyme_nnz_.push_back(0);
        enzyme_setup_.push_back(0.0);
        enzyme_residual_.push_back(0.0);
        enzyme_jacobian_.push_back(0.0);
        dependency_tracking_nnz_.push_back(0);
        dependency_tracking_setup_.push_back(0.0);
        dependency_tracking_residual_.push_back(0.0);
        dependency_tracking_jacobian_.push_back(0.0);

        try
        {
          const auto data = parseCase(case_file);

          // Jacobian via Enzyme
          JacobianT enzyme_jacobian = EnzymeJacobian(data);

          // Jacobian via DependencyTracking
          JacobianT dependency_tracking_jacobian = DependencyTrackingJacobian(data);

          // Compare DependencyTracking dependencies to Enzyme's
          success *= (dependency_tracking_jacobian.size() == enzyme_jacobian.size());
          for (IdxT i = 0; i < dependency_tracking_jacobian.size() && i < enzyme_jacobian.size(); ++i)
          {
            success *= (GridKit::Testing::isEqual(dependency_tracking_jacobian[i], enzyme_jacobian[i], tol));
          }
        }
        catch (const std::exception& error)
        {
          Log::error() << case_name << ": " << error.what() << '\n';
          success = false;
        }

        return success.report(("jacobian " + case_name).c_str());
      }

      /**
       * @brief Checks the derivatives of the system residual in all parameters
       * of the case in `case_file`, away from its initial state.
       */
      TestOutcome parameterJacobian(const std::filesystem::path& case_file)
      {
        TestStatus success = true;

        const std::string case_name = case_file.stem().stem().string();

        try
        {
          const auto data = parseCase(case_file);

          PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
          system.allocate();
          perturbVariables(system);
          system.evaluateResidual();
          system.evaluateParameterJacobian();

          JacobianT   enzyme(system.size());
          const auto& entries = system.parameterJacobian();
          for (size_t i = 0; i < entries.values.size(); ++i)
          {
            enzyme[entries.rows[i]][entries.cols[i]] += entries.values[i];
          }

          PhasorDynamics::SystemModel<DependencyTracking::Variable, IdxT> tracked(data);
          tracked.allocate();
          tracked.initialize();
          perturbVariables(tracked);

          // The parameters follow y and yp
          const size_t offset = 2 * tracked.size();
          for (IdxT i = 0; i < tracked.sizeParams(); ++i)
          {
            tracked.param().getData()[i].setVariableNumber(offset + i);
          }
          tracked.applyParameters();
          tracked.evaluateResidual();

          for (IdxT row = 0; row < system.size(); ++row)
          {
            for (const auto& [index, derivative] : tracked.getResidual().getData()[row].getDependencies())
            {
              if (index >= offset)
              {
                // NaN where there is no derivative, that is sqrt(S10) of a machine with S10 = 0
                if (!std::isnan(derivative))
                {
                  success *= isEqual(enzyme[row][index - offset], derivative, PARAMETER_TOLERANCE);
                }
                enzyme[row].erase(index - offset);
              }
            }
            // An entry without a dependency is zero
            for (const auto& [index, derivative] : enzyme[row])
            {
              success *= isEqual(derivative, ZERO<RealT>, PARAMETER_TOLERANCE);
            }
          }
        }
        catch (const std::exception& error)
        {
          Log::error() << case_name << ": " << error.what() << '\n';
          success = false;
        }

        return success.report(("parameterJacobian " + case_name).c_str());
      }

      /**
       * @brief Prints the timings of all checked cases, sorted by number of non-zeros.
       */
      void printTimings() const
      {
        // Case column fits the longest case name
        IdxT case_width = 4;
        for (const auto& case_name : case_names_)
        {
          if (case_name.size() > case_width)
          {
            case_width = case_name.size();
          }
        }
        case_width += 2;

        auto& output_stream = Log::summary();

        // Restored at the end, the stream is shared
        const auto flags     = output_stream.flags();
        const auto precision = output_stream.precision();

        output_stream << "Times in us per call (setup once); ratio = DependencyTracking / Enzyme.\n";
        output_stream << std::left << std::setw(static_cast<int>(case_width)) << "case"
                      << std::setw(20) << "method" << std::right
                      << std::setw(7) << "size"
                      << std::setw(8) << "nnz"
                      << std::setw(11) << "setup" << std::setw(8) << "ratio"
                      << std::setw(10) << "residual" << std::setw(8) << "ratio"
                      << std::setw(10) << "Jacobian" << std::setw(8) << "ratio" << '\n';

        output_stream << std::fixed << std::setprecision(1);

        std::vector<bool> printed(case_names_.size(), false);
        for (IdxT row = 0; row < case_names_.size(); ++row)
        {
          // Case with the fewest non-zeros among those not printed yet
          IdxT i = case_names_.size();
          for (IdxT j = 0; j < case_names_.size(); ++j)
          {
            if (!printed[j] && (i == case_names_.size() || enzyme_nnz_[j] < enzyme_nnz_[i]))
            {
              i = j;
            }
          }
          printed[i] = true;

          output_stream << std::left << std::setw(static_cast<int>(case_width)) << case_names_[i]
                        << std::setw(20) << "Enzyme" << std::right
                        << std::setw(7) << sizes_[i]
                        << std::setw(8) << enzyme_nnz_[i]
                        << std::setw(11) << enzyme_setup_[i] << std::setw(8) << ""
                        << std::setw(10) << enzyme_residual_[i] << std::setw(8) << ""
                        << std::setw(10) << enzyme_jacobian_[i] << '\n';

          output_stream << std::left << std::setw(static_cast<int>(case_width)) << case_names_[i]
                        << std::setw(20) << "DependencyTracking" << std::right
                        << std::setw(7) << sizes_[i]
                        << std::setw(8) << dependency_tracking_nnz_[i]
                        << std::setw(11) << dependency_tracking_setup_[i]
                        << std::setw(8) << dependency_tracking_setup_[i] / enzyme_setup_[i]
                        << std::setw(10) << dependency_tracking_residual_[i]
                        << std::setw(8) << dependency_tracking_residual_[i] / enzyme_residual_[i]
                        << std::setw(10) << dependency_tracking_jacobian_[i]
                        << std::setw(8) << dependency_tracking_jacobian_[i] / enzyme_jacobian_[i] << '\n';
        }

        output_stream.flags(flags);
        output_stream.precision(precision);
      }

    private:
      /// Largest measured difference: 5e-10, for branches with an impedance near 1e-4
      static constexpr RealT PARAMETER_TOLERANCE = 1.0e-9;

      static ModelDataT parseCase(const std::filesystem::path& case_file)
      {
        auto data = PhasorDynamics::parseSystemModelData(case_file);

        // Initial state from the sibling state file, where the case has one
        std::filesystem::path state_file = case_file;
        state_file.replace_extension().replace_extension(".state.json");
        if (std::filesystem::exists(state_file))
        {
          PhasorDynamics::applyState(state_file, data);
        }

        // No monitor output
        data.monitor_sink.clear();
        return data;
      }

      /// Move the variables off the steady state, so that all terms have derivatives
      template <typename SystemT>
      static void perturbVariables(SystemT& system)
      {
        constexpr RealT  STEP   = 0.01;
        constexpr size_t PERIOD = 5;

        for (IdxT i = 0; i < system.size(); ++i)
        {
          const RealT change        = STEP * static_cast<RealT>(i % PERIOD);
          system.y().getData()[i]  += change;
          system.yp().getData()[i] += change;
        }
      }

      JacobianT DependencyTrackingJacobian(const ModelDataT& data)
      {
        PhasorDynamics::SystemModel<DependencyTracking::Variable, IdxT> system(data);
        system.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' terms

        // Setup: the residual tracks the dependencies the Jacobian is built from
        auto start = ClockT::now();
        system.allocate();
        system.initialize();
        system.evaluateResidual();
        system.evaluateJacobian();
        auto stop = ClockT::now();

        const DurationT setup = stop - start;

        // Warm-up, untimed
        system.evaluateResidual();
        system.evaluateJacobian();

        start = ClockT::now();
        for (int i = 0; i < num_evaluations_; ++i)
        {
          system.evaluateResidual();
        }
        stop = ClockT::now();

        const DurationT residual = (stop - start) / num_evaluations_;

        start = ClockT::now();
        for (int i = 0; i < num_evaluations_; ++i)
        {
          system.evaluateJacobian();
        }
        stop = ClockT::now();

        const DurationT jacobian = (stop - start) / num_evaluations_;

        auto* system_jacobian = system.getCsrJacobian();

        sizes_.back()                        = system.size();
        dependency_tracking_nnz_.back()      = system_jacobian->getNnz();
        dependency_tracking_setup_.back()    = setup.count();
        dependency_tracking_residual_.back() = residual.count();
        dependency_tracking_jacobian_.back() = jacobian.count();

        auto& output_stream = Log::misc();
        output_stream << "Sparse Csr Matrix: System Jacobian with DependencyTracking\n";
        system_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(system_jacobian);
      }

      JacobianT EnzymeJacobian(const ModelDataT& data)
      {
        PhasorDynamics::SystemModel<ScalarT, IdxT> system(data);
        system.updateTime(0.0, 1.0); // Set alpha to 1.0 to verify d/dy' terms

        // Setup: allocate() also initializes and evaluates the residual and the first Jacobian
        auto start = ClockT::now();
        system.allocate();
        auto stop = ClockT::now();

        const DurationT setup = stop - start;

        // Warm-up, untimed
        system.evaluateResidual();
        system.evaluateJacobian();

        start = ClockT::now();
        for (int i = 0; i < num_evaluations_; ++i)
        {
          system.evaluateResidual();
        }
        stop = ClockT::now();

        const DurationT residual = (stop - start) / num_evaluations_;

        start = ClockT::now();
        for (int i = 0; i < num_evaluations_; ++i)
        {
          system.evaluateJacobian();
        }
        stop = ClockT::now();

        const DurationT jacobian = (stop - start) / num_evaluations_;

        auto* system_jacobian = system.getCsrJacobian();

        sizes_.back()           = system.size();
        enzyme_nnz_.back()      = system_jacobian->getNnz();
        enzyme_setup_.back()    = setup.count();
        enzyme_residual_.back() = residual.count();
        enzyme_jacobian_.back() = jacobian.count();

        auto& output_stream = Log::misc();
        output_stream << "Sparse Csr Matrix: System Jacobian with Enzyme\n";
        system_jacobian->print(output_stream);

        return GridKit::Testing::MapFromCsr(system_jacobian);
      }
    };
  } // namespace Testing
} // namespace GridKit

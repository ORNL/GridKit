/**
 * @file StabilizerTuning.cpp
 * @brief Settings of the IEEEST stabilizers of a case that best damp a set of faults.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <IpIpoptApplication.hpp>
#include <magic_enum/magic_enum.hpp>
#include <nlohmann/json.hpp>

#include <GridKit/Model/OptimizationEvaluator.hpp>
#include <GridKit/Solver/Optimization/IpoptInterface.hpp>
#include <GridKit/Utilities/CliArgs/CliArgs.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

#include "FaultSimulation.hpp"

using GridKit::PhasorDynamics::StudyData;
using GridKit::PhasorDynamics::Stabilizer::IeeestParameters;
using GridKit::Utilities::ArgType;
using GridKit::Utilities::CliArgs;
using Log = GridKit::Utilities::Logger;

/// Stabilizer settings to tune
static constexpr std::array SETTINGS{
    IeeestParameters::Ks,
    IeeestParameters::T1,
    IeeestParameters::T2,
    IeeestParameters::T3,
    IeeestParameters::T4,
};

/// Largest change of a setting, as a factor of its value in the case
static constexpr double RANGE = 2.0;

/**
 * @brief Minimize the speed deviations of the faults over the stabilizer settings
 *
 * The variables are the settings relative to those of the case, and the
 * objective is in percent of that of the case.
 */
class StabilizerTuning : public GridKit::Model::OptimizationEvaluator<double, std::size_t>
{
public:
  explicit StabilizerTuning(const std::vector<StudyData>& solver_files)
    : stabilizers_(solver_files.at(0).model_data.stabilizer)
  {
    std::vector<FaultSimulation::ParameterT> parameters;
    for (const auto& stabilizer : stabilizers_)
    {
      for (const auto setting : SETTINGS)
      {
        parameters.emplace_back(stabilizer.label(), static_cast<std::size_t>(setting));
      }
    }

    for (const auto& solver_file : solver_files)
    {
      faults_.push_back(std::make_unique<FaultSimulation>(solver_file, parameters));
    }
  }

  /// No constraints, and a dense Hessian
  int allocate() override
  {
    const std::size_t size = stabilizers_.size() * SETTINGS.size();
    for (auto* vector : {&x_, &x_lower_, &x_upper_, &gradient_, &z_lower_, &z_upper_})
    {
      vector->resize(size);
    }
    for (auto* vector : {&x_, &x_lower_, &x_upper_, &gradient_, &z_lower_, &z_upper_, &g_, &g_lower_, &g_upper_, &lambda_})
    {
      vector->allocate();
      vector->setToZero();
    }

    jacobian_ = std::make_unique<CsrMatrixT>(0, size, 0);
    jacobian_->allocateMatrixData(GridKit::memory::HOST);

    hessian_ = std::make_unique<CsrMatrixT>(size, size, size * (size + 1) / 2);
    hessian_->allocateMatrixData(GridKit::memory::HOST);
    std::size_t* row_ptrs = hessian_->getRowData();
    std::size_t* cols     = hessian_->getColData();
    row_ptrs[0]           = 0;
    for (std::size_t row = 0; row < size; ++row)
    {
      row_ptrs[row + 1] = row_ptrs[row] + row + 1;
      for (std::size_t col = 0; col <= row; ++col)
      {
        cols[row_ptrs[row] + col] = col;
      }
    }

    return tagInequality();
  }

  int tagInequality() override
  {
    return 0;
  }

  /// Start from the settings of the case
  int initialize() override
  {
    case_settings_ = faults_.at(0)->parameterValues();
    std::fill_n(x_.getData(), size(), 1.0);
    std::fill_n(x_lower_.getData(), size(), 1.0 / RANGE);
    std::fill_n(x_upper_.getData(), size(), RANGE);

    const int err = evaluateObjective();
    scale_        = PERCENT / f_;
    return err;
  }

  int evaluateObjective() override
  {
    const int err = evaluateFaults([this](FaultSimulation& fault)
                                   { fault.evaluateObjective(settings()); });

    f_ = 0.0;
    for (const auto& fault : faults_)
    {
      f_ += scale_ * fault->objective();
    }
    return err;
  }

  int evaluateGradient() override
  {
    const int err = evaluateDerivatives();

    gradient_.setToZero();
    for (const auto& fault : faults_)
    {
      for (std::size_t i = 0; i < gradient_.getSize(); ++i)
      {
        gradient_.getData()[i] += scale_ * case_settings_[i] * fault->gradient()[i];
      }
    }
    return err;
  }

  int evaluateHessian(double sigma) override
  {
    const int err = evaluateDerivatives();

    double* values = hessian_->getValues();
    std::fill_n(values, hessian_->getNnz(), 0.0);
    for (const auto& fault : faults_)
    {
      const double* entry = fault->hessian().data();
      double*       value = values;
      for (std::size_t row = 0; row < size(); ++row)
      {
        for (std::size_t col = 0; col <= row; ++col)
        {
          *value++ += sigma * scale_ * case_settings_[row] * case_settings_[col] * *entry++;
        }
      }
    }
    return err;
  }

  int evaluateConstraints() override
  {
    return 0;
  }

  int evaluateJacobian() override
  {
    return 0;
  }

  /// Write the case with the tuned settings
  void write(const std::filesystem::path& case_file, const std::filesystem::path& output_file) const
  {
    auto model = nlohmann::ordered_json::parse(std::ifstream(case_file));

    std::size_t               i      = 0;
    const std::vector<double> values = settings();
    for (const auto& stabilizer : stabilizers_)
    {
      auto device = std::ranges::find_if(model.at("devices"), [&](const auto& entry)
                                         { return entry.at("class") == stabilizer.device_class
                                                  && entry.at("id") == stabilizer.disambiguation_string; });
      for (const auto setting : SETTINGS)
      {
        device->at("params")[std::string(magic_enum::enum_name(setting))] = values[i++];
      }
    }

    std::ofstream(output_file) << model.dump(2) << '\n';
  }

private:
  static constexpr double PERCENT = 100.0;

  std::vector<double> settings() const
  {
    std::vector<double> values(case_settings_);
    for (std::size_t i = 0; i < values.size(); ++i)
    {
      values[i] *= x_.getData()[i];
    }
    return values;
  }

  /// The gradient and the Hessian of a point come from the same simulations
  int evaluateDerivatives()
  {
    const std::vector<double> values = settings();
    if (values == derivative_settings_)
    {
      return 0;
    }

    const int err = evaluateFaults([&values](FaultSimulation& fault)
                                   { fault.evaluateDerivatives(values); });
    derivative_settings_.clear();
    if (err == 0)
    {
      derivative_settings_ = values;
    }
    return err;
  }

  /// Evaluate the faults in parallel, and return the number of failed simulations
  template <typename FunctionT>
  int evaluateFaults(FunctionT evaluate)
  {
    int num_failed = 0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : num_failed)
#endif
    for (std::size_t i = 0; i < faults_.size(); ++i)
    {
      try
      {
        evaluate(*faults_[i]);
      }
      catch (const std::exception&)
      {
        ++num_failed;
      }
    }
    return num_failed;
  }

  std::vector<GridKit::PhasorDynamics::Stabilizer::IeeestData<double, std::size_t>> stabilizers_;
  std::vector<std::unique_ptr<FaultSimulation>>                                     faults_;

  double              scale_{1.0}; ///< To percent of the objective of the case
  std::vector<double> case_settings_;
  std::vector<double> derivative_settings_; ///< Settings of the current derivatives
};

int runApplication(int argc, const char* argv[])
{
  Log::raiseVerbosity(Log::SUMMARY);

  // The solver files, one for each fault, come before the options
  const char** options = std::find_if(argv + 1, argv + argc, [](const std::string& arg)
                                      { return arg.starts_with("-"); });

  std::vector<const char*> option_args{argv[0]};
  option_args.insert(option_args.end(), options, argv + argc);

  CliArgs args{{.name = {"--output-file", "-o"}, .help = "Case file to write with the tuned settings"},
               {.name = {"--reference-objective", "-r"},
                .help = "Tuned objective to check, in percent of that of the case",
                .type = ArgType::Real},
               {.name     = {"--solver-tolerance"},
                .help     = "Ipopt convergence tolerance, in percent of the objective of the case",
                .type     = ArgType::Real,
                .defaults = 0.1},
               {.name     = {"--tolerance", "-t"},
                .help     = "Relative tolerance of the objective check",
                .type     = ArgType::Real,
                .defaults = 1.0e-2}};
  args.parseArgs(static_cast<int>(option_args.size()), option_args.data());

  std::vector<StudyData> solver_files;
  for (const char** file = argv + 1; file != options; ++file)
  {
    solver_files.push_back(GridKit::PhasorDynamics::parseStudyData(*file));
    solver_files.back().model_data.monitor_sink.clear();
  }
  if (solver_files.empty())
  {
    Log::error() << "Usage: StabilizerTuning <solver-file>... [options]\n";
    return 1;
  }

  StabilizerTuning tuning(solver_files);
  if (tuning.allocate() != 0 || tuning.initialize() != 0)
  {
    return 1;
  }

  // Exact Hessians come from the model
  Ipopt::SmartPtr<Ipopt::IpoptApplication> app              = IpoptApplicationFactory();
  const double                             solver_tolerance = args["solver-tolerance"].as<double>();
  if (!app->Options()->SetNumericValue("tol", solver_tolerance)
      || !app->Options()->SetNumericValue("compl_inf_tol", solver_tolerance))
  {
    return 1;
  }
  if (app->Initialize() != Ipopt::Solve_Succeeded)
  {
    return 1;
  }

  Ipopt::SmartPtr<Ipopt::TNLP> problem = new AnalysisManager::SteadyState::IpoptInterface<double, std::size_t>(&tuning);
  if (app->OptimizeTNLP(problem) != Ipopt::Solve_Succeeded)
  {
    Log::error() << "Ipopt did not find an optimal solution\n";
    return 1;
  }

  const double objective = tuning.f();
  Log::summary() << std::format("Tuned objective {:.2f} percent of that of the case\n", objective);

  if (!args["output-file"].empty())
  {
    tuning.write(solver_files[0].system_model_file, args["output-file"]());
  }

  if (!args["reference-objective"].empty())
  {
    const double reference = args["reference-objective"].as<double>();
    const double error     = std::abs(objective - reference) / std::abs(reference);
    if (error > args["tolerance"].as<double>())
    {
      Log::error() << std::format("Tuned objective differs from the reference {} percent by {:.1e}\n", reference, error);
      return 1;
    }
  }

  return 0;
}

int main(int argc, const char* argv[])
{
  try
  {
    return runApplication(argc, argv);
  }
  catch (const std::exception& error)
  {
    Log::error() << "StabilizerTuning failed: " << error.what() << '\n';
  }

  return 1;
}

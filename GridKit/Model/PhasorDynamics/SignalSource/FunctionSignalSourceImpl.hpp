#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSource.hpp>
#include <GridKit/Model/PhasorDynamics/SignalSource/FunctionSignalSourceData.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Construct with values from input data
     */
    template <typename scalar_type, typename index_type>
    FunctionSignalSource<scalar_type, index_type>::FunctionSignalSource(const ModelDataT& data)
    {
      initializeParameters(data);
      if (!data.initial_values.empty())
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "FunctionSignalSource");
        sr_                       = initial_values.requireReal(InitialValue::sr);
        si_                       = initial_values.requireReal(InitialValue::si);
        this->has_initial_values_ = true;
      }
      size_ = 0;
    }

    template <typename scalar_type, typename index_type>
    FunctionSignalSource<scalar_type, index_type>::~FunctionSignalSource()
    {
    }

    template <typename scalar_type, typename index_type>
    FunctionSignalSource<scalar_type, index_type>::FuncT
    FunctionSignalSource<scalar_type, index_type>::parseFunction(const std::string& expr)
    {
      if (expr == "sin")
      {
        return [](RealT t)
        { return static_cast<ScalarT>(std::sin(t)); };
      }
      if (expr == "cos")
      {
        return [](RealT t)
        { return static_cast<ScalarT>(std::cos(t)); };
      }

      throw std::runtime_error("FunctionSignalSource: Unsupported function");
    }

    /**
     * @brief Set value from input data
     */
    template <typename scalar_type, typename index_type>
    void FunctionSignalSource<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using Parameters = ModelDataT::Parameters;
      if (data.parameters.contains(Parameters::Fr))
      {
        auto fr = std::get<std::string>(data.parameters.at(Parameters::Fr));
        f_real_ = parseFunction(fr);
      }
      if (data.parameters.contains(Parameters::Fi))
      {
        auto fi = std::get<std::string>(data.parameters.at(Parameters::Fi));
        f_imag_ = parseFunction(fi);
      }
    }

    template <typename scalar_type, typename index_type>
    void FunctionSignalSource<scalar_type, index_type>::updateTime(RealT t, RealT a)
    {
      Component<ScalarT, IdxT>::updateTime(t, a);
      s_real_ = f_real_(t);
      s_imag_ = f_imag_(t);
    }

    /**
     * @brief Set the component ID
     */
    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
    {
      gridkit_component_id_ = component_id;
      return 0;
    }

    /**
     * @brief Link up assigned signal nodes
     */
    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::allocate()
    {
      using SignalOut = FunctionSignalSourceSignalOutputs;

      if (auto sr_port = ports_.out[SignalOut::sr])
      {
        sr_port.link(&s_real_, &sr_index_);
      }
      if (auto si_port = ports_.out[SignalOut::si])
      {
        si_port.link(&s_imag_, &si_index_);
      }

      allocated_ = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks FunctionSignalSource<scalar_type, index_type>::verify() const
    {
      return {};
    }

    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::initialize()
    {
      const auto real = f_real_(this->time_);
      const auto imag = f_imag_(this->time_);
      if (this->has_initial_values_
          && !(std::abs(static_cast<RealT>(real) - sr_) <= INITIAL_STATE_TOLERANCE<RealT>
               && std::abs(static_cast<RealT>(imag) - si_) <= INITIAL_STATE_TOLERANCE<RealT>) )
      {
        Log::error() << "FunctionSignalSource: supplied output disagrees with source\n";
        return 1;
      }
      s_real_ = real;
      s_imag_ = imag;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    template <class State>
    void FunctionSignalSource<scalar_type, index_type>::steadyState(State& state) const
    {
      using V = typename ModelDataT::InitialValues;
      state.fix(V::sr, f_real_(0.0));
      state.fix(V::si, f_imag_(0.0));
    }

    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::tagDifferentiable()
    {
      return 0;
    }

    template <class scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::setAbsoluteTolerance(RealT)
    {
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::evaluateResidual()
    {
      return 0;
    }

    /**
     * @brief Construct the empty Jacobian for this stateless source.
     */
    template <typename scalar_type, typename index_type>
    int FunctionSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCoo();
    }

  } // namespace PhasorDynamics
} // namespace GridKit

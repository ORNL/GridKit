/**
 * @file Component.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Base class of EMT components.
 */

#pragma once

#include <cassert>
#include <complex>
#include <cstddef>
#include <functional>
#include <numeric>
#include <optional>
#include <span>
#include <string>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/LinearAlgebra/Vector/Vector.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Model/Signal/Signal.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename scalar_type, typename index_type>
    class Bus;

    template <typename scalar_type, typename index_type>
    class SystemModel;

    /// Signal input whose entries change where the same entries of `variable` are zero
    template <Utilities::SizedEnum InputT, Utilities::SizedEnum VariableT>
    struct ZeroCrossing
    {
      InputT    input;
      VariableT variable;
    };

    template <Utilities::SizedEnum InputT, Utilities::SizedEnum VariableT>
    ZeroCrossing(InputT, VariableT) -> ZeroCrossing<InputT, VariableT>;

    /// Constant sizes and a final type, so Enzyme sees the layout and calls the kernels directly
    template <typename ModelT>
    concept FixedLayout =
        std::is_final_v<ModelT>
        && ModelT::NUM_INTERNAL_VARIABLES.size() == Utilities::enum_size<typename ModelT::InternalVariablesT>()
        && ModelT::NUM_BUS_VARIABLES.size() == Utilities::enum_size<typename ModelT::BusesT>()
        && ModelT::NUM_INPUT_VARIABLES.size() == Utilities::enum_size<typename ModelT::SignalInputsT>();

    /**
     * @brief EMT component, which views its blocks of the system vectors
     *
     * A component owns its variables. At a bus it reads the voltage and adds to
     * the current balance. A signal output is one of its variables, and a
     * signal input reads a variable of another component or a system input.
     *
     * Values, tolerances and parameters are `LinearAlgebra::Vector`, read
     * through `getData()`. Indices are `std::vector`, as in PhasorDynamics.
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::Evaluator<scalar_type, index_type>
    {
      friend class SystemModel<scalar_type, index_type>;

      using EvaluatorT = Model::Evaluator<scalar_type, index_type>;

    protected:
      using ScalarT      = scalar_type;
      using IdxT         = index_type;
      using RealT        = typename EvaluatorT::RealT;
      using VectorT      = typename EvaluatorT::VectorT;
      using CsrMatrixT   = typename EvaluatorT::CsrMatrixT;
      using RealVectorT  = LinearAlgebra::Vector<RealT, IdxT>;
      using IndexVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using BusT         = Bus<ScalarT, IdxT>;
      using SignalT      = Model::Signal<IdxT>;

    private:
      struct Time
      {
        RealT t{ZERO<RealT>};
        RealT alpha{ONE<RealT>};
      };

      Time  local_time_;
      Time* clock_{&local_time_}; ///< Bound components share the system time and Jacobian coefficient.

    public:
      /// Derivative entries in global indices
      struct CooBuffer
      {
        int resize(IdxT capacity)
        {
          if (rows.resize(capacity) != 0 || cols.resize(capacity) != 0 || values.resize(capacity) != 0)
          {
            return 1;
          }
          return 0;
        }

        IndexVectorT rows;
        IndexVectorT cols;
        RealVectorT  values;
        IdxT         nnz{0};
      };

      /// Number of entries of a monitor and the value of each, once the system is allocated
      struct Monitored
      {
        IdxT                         size{0};
        std::function<ScalarT(IdxT)> value;
      };

      virtual ~Component() = default;

      virtual Model::ConfigurationChecks verify() const = 0;

      /// Models with instantaneous outputs specify which derivatives their equations determine.
      template <Utilities::SizedEnum OutputT>
      static constexpr InitialDerivative initialDerivative(OutputT)
      {
        return InitialDerivative::waveform;
      }

      /// Connect `bus` to a bus port
      int connect(IdxT port, const BusT& bus);

      /// Connect `signal` to a signal input
      int connect(IdxT input, const SignalT& signal);

      /// Size of internal variable `variable`
      template <Utilities::SizedEnum VariableT>
      IdxT size(VariableT variable) const
      {
        const auto index = static_cast<IdxT>(variable);
        assert(index + 1 < variable_offsets_.size());
        return variable_offsets_[index + 1] - variable_offsets_[index];
      }

      /// Number of entries of signal input `input`
      template <Utilities::SizedEnum InputT>
      IdxT inputSize(InputT input) const
      {
        const auto index = static_cast<IdxT>(input);
        return input_offsets_[index + 1] - input_offsets_[index];
      }

      /// Values of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> y(VariableT variable)
      {
        return internal(y_, variable);
      }

      /// Derivatives of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> yp(VariableT variable)
      {
        return internal(yp_, variable);
      }

      /// Residuals of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> getResidual(VariableT variable)
      {
        return internal(f_, variable);
      }

      /// Absolute tolerances of internal variable `variable`, once the system is allocated
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> absoluteTolerance(VariableT variable)
      {
        return internal(abs_tol_, variable);
      }

      /// Entries of monitor `monitor`
      template <Utilities::SizedEnum MonitorT>
      const Monitored& monitored(MonitorT monitor) const
      {
        const auto index = static_cast<size_t>(monitor);
        assert(index < monitors_.size() && monitors_[index].value);
        return monitors_[index];
      }

      /// Case id
      const std::string& id() const
      {
        return id_;
      }

      int bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, VectorT& inputs);

      /**
       * @brief Set system frequency and power bases.
       *
       * @param[in] freq_system_base - System frequency base in Hz.
       * @param[in] va_system_base - System power base in VA.
       */
      void setSystemBase(RealT freq_system_base, RealT va_system_base)
      {
        freq_system_base_ = freq_system_base;
        va_system_base_   = va_system_base;
      }

      /// A model without kernels has no derivative entries
      int allocate() override
      {
        return 0;
      }

      /// Initialize only this component's variables and history from the supplied
      /// port values and initial bus voltages, independently of component order.
      int initialize() override = 0;

      /// Components with only algebraic equations inherit the layout's all-false tags
      int tagDifferentiable() override
      {
        return 0;
      }

      /// The relative tolerance, unless a model scales its own
      int setAbsoluteTolerance(RealT rel_tol) override
      {
        return abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      }

      int evaluateResidual() override;

      int evaluateJacobian() override;

      void updateTime(RealT t, RealT alpha) override
      {
        *clock_ = {t, alpha};
      }

      IdxT size() override
      {
        return size_;
      }

      IdxT nnz() override
      {
        return jacobian_entries_.nnz;
      }

      bool hasJacobian() override
      {
        return true;
      }

      VectorT& y() override
      {
        return y_;
      }

      const VectorT& y() const override
      {
        return y_;
      }

      VectorT& yp() override
      {
        return yp_;
      }

      const VectorT& yp() const override
      {
        return yp_;
      }

      VectorT& getResidual() override
      {
        return f_;
      }

      const VectorT& getResidual() const override
      {
        return f_;
      }

      VectorT& absoluteTolerance() override
      {
        return abs_tol_;
      }

      const VectorT& absoluteTolerance() const override
      {
        return abs_tol_;
      }

      std::vector<bool>& tag() override
      {
        return tag_;
      }

      const std::vector<bool>& tag() const override
      {
        return tag_;
      }

      [[noreturn]] IdxT sizeQuadrature() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] IdxT sizeParams() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& yB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& yB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& ypB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& ypB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_up() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_up() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_lo() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_lo() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int initializeAdjoint() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointResidual() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }

    protected:
      using NotImplementedError = GridKit::Utilities::NotImplementedError;

      /// Magnitudes of the terms of one residual at the initial state, which scale its check
      struct InitialState
      {
        struct Injection
        {
          std::complex<RealT> sum{};
          RealT               scale{ZERO<RealT>};
        };

        RealT     scale{ZERO<RealT>};
        Injection dc;
        Injection ac;

        /// Add a constant or, at angular frequency `omega`, a sinusoidal current to a bus balance
        void addCurrent(std::complex<RealT> current, RealT omega)
        {
          Injection* injection = &dc;
          if (omega > ZERO<RealT>)
          {
            injection = &ac;
          }
          scale            += std::abs(current);
          injection->sum   += current;
          injection->scale += std::abs(current);
        }
      };

      /// Add the terms of each residual of this component, and its currents into its buses
      virtual int checkInitialState(std::span<InitialState>)
      {
        return 0;
      }

      Component();

      template <FixedLayout ModelT>
      explicit Component(std::type_identity<ModelT>);

      void setLayout(const std::vector<IdxT>& variables,
                     const std::vector<IdxT>& buses,
                     const std::vector<IdxT>& signal_inputs);

      /// Monitor internal variable `variable` as `monitor`
      template <Utilities::SizedEnum MonitorT, Utilities::SizedEnum VariableT>
      void setMonitor(MonitorT monitor, VariableT variable)
      {
        setMonitor(monitor, size(variable), [this, variable](IdxT entry)
                   { return y(variable)[entry]; });
      }

      /// Monitor `entries` values as `monitor`, where `value(k)` is entry k in the documented units
      template <Utilities::SizedEnum MonitorT>
      void setMonitor(MonitorT monitor, IdxT entries, std::function<ScalarT(IdxT)> value)
      {
        monitors_.resize(Utilities::enum_size<MonitorT>());
        monitors_[static_cast<size_t>(monitor)] = {entries, std::move(value)};
      }

      /// Local index of the first entry of internal variable `variable`
      template <Utilities::SizedEnum VariableT>
      IdxT offset(VariableT variable) const
      {
        return variable_offsets_[static_cast<IdxT>(variable)];
      }

      /// Signal of internal variable `variable`, for a component of a system
      template <Utilities::SizedEnum VariableT>
      SignalT internalSignal(VariableT variable) const
      {
        return SignalT::variable(offset_ + offset(variable), size(variable));
      }

      /// System index of the first residual of internal variable `variable`, for a component of a system
      template <Utilities::SizedEnum VariableT>
      IdxT residualIndex(VariableT variable) const
      {
        return offset_ + offset(variable);
      }

      /// Bus connected to bus port `port`
      template <Utilities::SizedEnum PortT>
      const BusT& connectedBus(PortT port) const
      {
        return *bus_ports_[static_cast<IdxT>(port)];
      }

      /// Index of the first external value of bus port `port`, among the external values and the residuals at the buses
      template <Utilities::SizedEnum PortT>
      IdxT busOffset(PortT port) const
      {
        return bus_offsets_[static_cast<IdxT>(port)];
      }

      /// Index of the first external value of signal input `input`, after those of the buses
      template <Utilities::SizedEnum InputT>
      IdxT inputOffset(InputT input) const
      {
        return input_offsets_[static_cast<IdxT>(input)];
      }

      template <typename ModelT, typename T>
      void evaluateKernels(const ModelT& model, const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename ModelT>
      int evaluateResidual(const ModelT& model);

      /// Derivative entries and partials of a model whose parameters size its layout
      template <typename ModelT>
      int allocate(const ModelT& model);

      /// Partials at the current values, then dF/dy + alpha dF/dy', of such a model that is not linear
      template <typename ModelT>
      int evaluateJacobian(const ModelT& model);

      /// Enzyme dF/dy + alpha dF/dy' of a fixed-layout model
      template <FixedLayout ModelT>
      int evaluateJacobian(const ModelT& model);

      /// Simulation time [s], shared with the monitor and time-dependent models.
      const RealT& time() const
      {
        return clock_->t;
      }

      VectorT           y_;                             ///< Internal values, a view of the system values once bound
      VectorT           yp_;                            ///< Internal derivatives, a view of the system derivatives once bound
      VectorT           f_;                             ///< Internal residuals, a view of the system residuals once bound
      VectorT           abs_tol_;                       ///< Internal absolute tolerances, a view of the system tolerances once bound
      std::vector<bool> tag_;                           ///< Internal variables whose derivatives a residual uses
      std::vector<bool> external_tag_;                  ///< Bus voltages whose derivatives a residual uses, in bus order
      RealT             freq_system_base_{ZERO<RealT>}; ///< System frequency base [Hz]
      RealT             va_system_base_{ZERO<RealT>};   ///< System power base [VA]

      /// System indices of the internal and external values and residuals.
      /// A system input has no variable index.
      std::vector<IdxT> variable_indices_;
      std::vector<IdxT> residual_indices_;

    private:
      /// Entries of internal variable `variable` in `vector`, a view of the internal block
      template <Utilities::SizedEnum VariableT>
      std::span<ScalarT> internal(VectorT& vector, VariableT variable)
      {
        return {vector.getData() + offset(variable), size(variable)};
      }

      template <typename ModelT>
      int evaluatePartials(const ModelT& model);

      /// Number of local residuals of a fixed layout: internal, then buses
      template <FixedLayout ModelT>
      static constexpr IdxT residualSize()
      {
        return std::accumulate(ModelT::NUM_INTERNAL_VARIABLES.begin(), ModelT::NUM_INTERNAL_VARIABLES.end(), IdxT{0})
               + std::accumulate(ModelT::NUM_BUS_VARIABLES.begin(), ModelT::NUM_BUS_VARIABLES.end(), IdxT{0});
      }

      /// Number of local values of a fixed layout: internal, buses, then signal inputs
      template <FixedLayout ModelT>
      static constexpr IdxT valueSize()
      {
        return residualSize<ModelT>()
               + std::accumulate(ModelT::NUM_INPUT_VARIABLES.begin(), ModelT::NUM_INPUT_VARIABLES.end(), IdxT{0});
      }

      std::pair<const ScalarT*, const ScalarT*> gather();
      void                                      scatter(const ScalarT* f);
      void                                      setIndices();

      std::string                         id_;
      IdxT                                size_{0};          ///< Number of internal variables
      IdxT                                buses_size_{0};    ///< Number of external values of the buses
      IdxT                                offset_{0};        ///< System index of the first internal variable
      std::vector<IdxT>                   variable_offsets_; ///< First local index of each internal variable, then the internal size
      std::vector<IdxT>                   bus_offsets_;      ///< First external value of each bus, then their number
      std::vector<IdxT>                   input_offsets_;    ///< First external value of each signal input, then the external size
      std::vector<const BusT*>            bus_ports_;        ///< Bus at each bus port
      std::vector<std::optional<SignalT>> signal_inputs_;    ///< Signal at each signal input
      std::vector<Monitored>              monitors_;         ///< Entries of each monitor

      VectorT     local_y_;          ///< External values, gathered from the system
      VectorT     local_yp_;         ///< Derivatives of the bus voltages, gathered from the system
      VectorT     local_f_;          ///< Local residuals: internal, then buses
      CooBuffer   jacobian_entries_; ///< Jacobian entries in system indices
      RealVectorT dfdy_;             ///< dF/dy of each entry
      RealVectorT dfdyp_;            ///< dF/dy' of each entry

      std::span<const ScalarT> system_y_;          ///< System values, once bound
      std::span<const ScalarT> system_yp_;         ///< System derivatives, once bound
      std::span<const ScalarT> system_inputs_;     ///< System inputs, once bound
      ScalarT*                 system_f_{nullptr}; ///< System residuals, once bound
    };

    /// Return the component as its concrete model, or nullptr on a mismatch.
    template <typename ModelT, typename ScalarT, typename IdxT>
    ModelT* modelCast(Component<ScalarT, IdxT>* component)
    {
      static_assert(std::is_final_v<ModelT>);
      if (component == nullptr || typeid(*component) != typeid(ModelT))
      {
        return nullptr;
      }
      return static_cast<ModelT*>(component);
    }
  } // namespace EMT
} // namespace GridKit

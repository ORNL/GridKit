/**
 * @file DroopGovernor.hpp
 * @brief Droop governor defined outside the PhasorDynamics component library
 */

#pragma once

#include <algorithm>
#include <iterator>

#include <GridKit/AutomaticDifferentiation/Enzyme/SparseJacobians.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/ComponentData.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Example
  {
    /// Parameters of a `DroopGovernor`
    enum class DroopGovernorParameters : size_t
    {
      R,  ///< \f$R\f$ Permanent droop
      T1, ///< \f$T_1\f$ Valve time constant
      Dt, ///< \f$D_t\f$ Turbine damping coefficient
    };

    /// Signal inlets of a `DroopGovernor`
    enum class DroopGovernorSignalInputs : size_t
    {
      speed, ///< \f$\omega\f$ Machine speed deviation
    };

    /// Signal outlets of a `DroopGovernor`
    enum class DroopGovernorSignalOutputs : size_t
    {
      pmech, ///< \f$P_m\f$ Mechanical power
    };

    /// Initial values of a `DroopGovernor`
    enum class DroopGovernorInitialValues : size_t
    {
      pmech,
      speed,
      pref,
    };

    /// Model data of a `DroopGovernor`
    using DroopGovernorData =
        PhasorDynamics::ComponentData<double,
                                      size_t,
                                      DroopGovernorParameters,
                                      Utilities::EmptyEnum,
                                      DroopGovernorSignalInputs,
                                      DroopGovernorSignalOutputs,
                                      Utilities::EmptyEnum,
                                      DroopGovernorInitialValues>;

    /// Type of the manifest of the `DroopGovernor` data
    using DroopGovernorManifest =
        PhasorDynamics::ComponentManifest<DroopGovernorParameters,
                                          Utilities::EmptyEnum,
                                          DroopGovernorSignalInputs,
                                          DroopGovernorSignalOutputs,
                                          Utilities::EmptyEnum,
                                          DroopGovernorInitialValues>;

    /// Units, symbols and descriptions of the `DroopGovernor` data
    inline constexpr DroopGovernorManifest DROOP_GOVERNOR_MANIFEST{
        .class_name     = "DroopGovernor",
        .description    = "Droop governor with a valve lag",
        .parameters     = {{
            {DroopGovernorParameters::R, "p.u.", "R", "Permanent droop"},
            {DroopGovernorParameters::T1, "s", "T_1", "Valve time constant"},
            {DroopGovernorParameters::Dt, "p.u.", "D_t", "Turbine damping"},
        }},
        .buses          = {},
        .inputs         = {{
            {DroopGovernorSignalInputs::speed, "Speed deviation"},
        }},
        .outputs        = {{
            {DroopGovernorSignalOutputs::pmech, "Mechanical power"},
        }},
        .monitors       = {},
        .initial_values = {{
            {DroopGovernorInitialValues::pmech, "p.u.", "Mechanical power"},
            {DroopGovernorInitialValues::speed, "p.u.", "Speed deviation"},
            {DroopGovernorInitialValues::pref, "p.u.", "Governor reference"},
        }},
    };
    static_assert(DROOP_GOVERNOR_MANIFEST.complete());

    /**
     * @brief Droop governor with a valve lag
     *
     * \f{aligned}{
     *   T_1 \dot{P}_v &= \frac{P_\mathrm{ref} - \omega}{R} - P_v \\
     *   0 &= -P_m + P_v - D_t \omega
     * \f}
     */
    class DroopGovernor : public PhasorDynamics::Component<double, size_t>
    {
    private:
      using ScalarT      = double;
      using IdxT         = size_t;
      using ModelDataT   = DroopGovernorData;
      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;
      using SignalIn     = DroopGovernorSignalInputs;
      using SignalOut    = DroopGovernorSignalOutputs;

      /// Internal variables
      enum InternalVariables : size_t
      {
        PV, ///< \f$P_v\f$ Valve position
        PM, ///< \f$P_m\f$ Mechanical power
      };

      /// External variables
      enum ExternalVariables : size_t
      {
        SPEED, ///< \f$\omega\f$ Machine speed deviation
      };

    public:
      /**
       * @brief Read the parameters and initial values
       *
       * @param[in] data Model data
       */
      DroopGovernor(const ModelDataT& data)
      {
        using Parameter    = ModelDataT::Parameters;
        using InitialValue = ModelDataT::InitialValues;

        const Model::ParameterReader    parameters(data, "DroopGovernor");
        const Model::InitialValueReader initial_values(data, "DroopGovernor");

        R_  = parameters.readReal(Parameter::R).value_or(R_);
        T1_ = parameters.readReal(Parameter::T1).value_or(T1_);
        Dt_ = parameters.readReal(Parameter::Dt).value_or(Dt_);

        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);

        size_ = Utilities::enum_size<InternalVariables>();
      }

      /// Signal ports
      SignalPortsT& getPorts()
      {
        return ports_;
      }

      /// Set the component ID
      int setGridKitComponentID(IdxT component_id) override
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Size the vectors and link the signal outlet
       */
      int allocate() override
      {
        allocateVectors(size_);
        tag_.resize(size_);
        variable_indices_.resize(size_);
        residual_indices_.resize(size_);
        for (IdxT i = 0; i < size_; ++i)
        {
          setVariableIndex(i, i);
          setResidualIndex(i, i);
        }

        const auto signal_size = Utilities::enum_size<ExternalVariables>();
        ws_.resize(signal_size);
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        if (auto port = ports_.out.get<SignalOut::pmech>())
        {
          port.link(&y_.getData()[PM], &getVariableIndex(PM));
        }

        allocated_ = true;
        return 0;
      }

      /// Check the parameters and the signal ports
      Model::ConfigurationChecks verify() const override
      {
        Model::ConfigurationChecks checks("DroopGovernor");

        checks.check(R_ != ZERO<RealT>, "R must be nonzero");
        checks.check(T1_ > ZERO<RealT>, "T1 must be positive");
        checks.check(ports_.in.get<SignalIn::speed>().linked(),
                     "speed signal must be linked");
        checks.check(ports_.out.get<SignalOut::pmech>().connected(),
                     "pmech signal must be assigned");

        return checks;
      }

      /**
       * @brief Write the initial values and check that they are at rest
       */
      int initialize() override
      {
        if (!allocated_ || !verifyAndLog())
        {
          return 1;
        }

        const ScalarT ws[] = {speed_};
        const ScalarT y[]  = {(pref_ - speed_) / R_, pmech_};

        ScalarT yp[std::size(y)]{};
        ScalarT f[std::size(y)]{};
        evaluateInternalResidual(y, yp, nullptr, ws, f);
        if (!verifyInitialResidual(f))
        {
          return 1;
        }

        std::copy_n(y, std::size(y), y_.getData());
        y_.setDataUpdated();
        yp_.setToZero();
        return 0;
      }

      /// Identify the differential variables
      int tagDifferentiable() override
      {
        tag_[PV] = true;
        tag_[PM] = false;
        return 0;
      }

      /// Set the absolute tolerance of each variable
      int setAbsoluteTolerance(RealT rel_tol) override
      {
        abs_tol_.setToConst(rel_tol);
        return 0;
      }

      /// Set the system variable index of the signal inlet
      int setSignalIndices() override
      {
        if (auto port = ports_.in.get<SignalIn::speed>())
        {
          ws_indices_[SPEED] = port.signalVariableIndex();
        }
        return 0;
      }

      /**
       * @brief Residuals of the valve lag and of the turbine output
       *
       * @param[in] y Internal variables
       * @param[in] yp Internal variable derivatives
       * @param[in] wb Bus variables, not used
       * @param[in] ws Signal variables
       * @param[out] f Internal residuals
       */
      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const ScalarT pv    = y[PV];
        const ScalarT pmech = y[PM];
        const ScalarT speed = ws[SPEED];

        f[PV] = -yp[PV] + ((pref_ - speed) / R_ - pv) / T1_;
        f[PM] = -pmech + pv - Dt_ * speed;

        return 0;
      }

      /// Read the signal inlet and evaluate the internal residuals
      int evaluateResidual() override
      {
        if (auto port = ports_.in.get<SignalIn::speed>())
        {
          ws_.getData()[SPEED] = port.readSignal();
        }

        evaluateInternalResidual(y_.getData(),
                                 yp_.getData(),
                                 nullptr,
                                 ws_.getData(),
                                 f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Sparse Jacobian of the internal residuals by Enzyme
       */
      int evaluateJacobian() override
      {
        using namespace Enzyme::Sparse;
        constexpr auto KERNEL = MemberFunctions::InternalResidualWithSignal;

        const size_t size        = size_;
        const size_t signal_size = ws_indices_.size();

        if (J_rows_buffer_ == nullptr)
        {
          // Capacity of the three blocks below
          const size_t buffer_size = 2 * size * size + size * signal_size;
          J_rows_buffer_           = new IdxT[buffer_size];
          J_cols_buffer_           = new IdxT[buffer_size];
          J_vals_buffer_           = new RealT[buffer_size];
        }

        nnz_ = 0;

        DfDy<DroopGovernor, KERNEL>::eval(this,
                                          size,
                                          size,
                                          residual_indices_.data(),
                                          variable_indices_.data(),
                                          y_.getData(),
                                          yp_.getData(),
                                          nullptr,
                                          ws_.getData(),
                                          J_rows_buffer_,
                                          J_cols_buffer_,
                                          J_vals_buffer_,
                                          nnz_);

        DfDyp<DroopGovernor, KERNEL>::eval(this,
                                           size,
                                           size,
                                           residual_indices_.data(),
                                           variable_indices_.data(),
                                           y_.getData(),
                                           yp_.getData(),
                                           nullptr,
                                           ws_.getData(),
                                           alpha_,
                                           J_rows_buffer_,
                                           J_cols_buffer_,
                                           J_vals_buffer_,
                                           nnz_);

        DfDws<DroopGovernor, KERNEL>::eval(this,
                                           size,
                                           signal_size,
                                           residual_indices_.data(),
                                           ws_indices_.data(),
                                           y_.getData(),
                                           yp_.getData(),
                                           nullptr,
                                           ws_.getData(),
                                           J_rows_buffer_,
                                           J_cols_buffer_,
                                           J_vals_buffer_,
                                           nnz_);

        return constructCoo();
      }

    private:
      // Parameters
      RealT R_{0.05};
      RealT T1_{0.5};
      RealT Dt_{0.0};

      // Initial values
      RealT pmech_{0.0};
      RealT speed_{0.0};
      RealT pref_{0.0};

      SignalPortsT ports_;
    };
  } // namespace Example
} // namespace GridKit

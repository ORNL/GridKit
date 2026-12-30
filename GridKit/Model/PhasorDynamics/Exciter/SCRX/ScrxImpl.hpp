/**
 * @file ScrxImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SCRX exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SCRX/Scrx.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/EnumMap.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct an SCRX exciter from model data
       *
       * @param[in] data Parameters and monitored variables.
       */
      template <typename scalar_type, typename index_type>
      Scrx<scalar_type, index_type>::Scrx(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<ScrxInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<ScrxExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<ScrxCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Scrx<scalar_type, index_type>::~Scrx() = default;

      /**
       * @brief Set the component ID
       *
       * @param[in] component_id Identifier assigned by the system model.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the field-voltage output
       *
       * @return Zero on success.
       * @post A connected `efd` node refers to the field-voltage output, which
       *       the machine sets before initialize().
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        w_.setToZero();

        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<ScrxSignalOutputs::efd>())
        {
          port.link(&h[EFD], &h_indices[EFD]);
        }

        return 0;
      }

      /**
       * @brief Check the parameters, bus and signals
       *
       * The bus is required when `ec`, or `et` of a bus-fed source, is not
       * connected.
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Scrx<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Scrx");

        checks.check(Tb_ > ZERO<RealT> || Ta_ == ZERO<RealT>, "Ta must be zero when Tb is zero");
        checks.check(K_ != ZERO<RealT>, "K must be nonzero");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(Cswitch_ == ZERO<RealT> || Cswitch_ == ONE<RealT>, "Cswitch must be 0 or 1");

        if (!ports_.in.template get<ScrxSignalInputs::ec>()
            || (Cswitch_ == ZERO<RealT> && !ports_.in.template get<ScrxSignalInputs::et>()))
        {
          bus_ports_.verify(checks, this->parent_);
        }

        checks.check(ports_.out.template get<ScrxSignalOutputs::efd>().linked(),
                     "required efd output signal is not assigned");
        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          const auto& port = ports_.in[input];
          if (port.connected() && !port.linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(input)));
          }
        }
        return checks;
      }

      /**
       * @brief Initialize SCRX at rest from the field voltage of the machine
       *
       * @return Zero on success; nonzero when the configuration is invalid, the
       *         source multiplier is zero, or \f$E_{\mathrm{fd}}'\f$ is outside
       *         its limits.
       * @pre allocate() has completed.
       * @pre The machine has set `efd` and every connected input except `vref`
       *      has its initial value.
       * @post `efd` is unchanged and a connected `vref` has the voltage reference.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }

        ec_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::ec>());
        et_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::et>());

        // Separate limiter coefficients keep the summing junction sparse-solvable in Enzyme.
        uel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::vuel>().connected());
        oel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::voel>().connected());

        Utilities::EnumMap<ScrxSignalInputs, ScalarT> initial;
        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          if (const auto& port = ports_.in[input])
          {
            initial[input] = port.readSignal();
          }
        }

        ScalarT vt{0.0};
        if (const auto& bus = bus_ports_.template get<ScrxBuses::bus>(); bus.connected())
        {
          const auto& vr = bus->Vr();
          const auto& vi = bus->Vi();
          vt             = std::sqrt(vr * vr + vi * vi);
        }

        auto*       y = y_.getData();
        const auto* h = h_.getData();

        const ScalarT ec   = initial[ScrxSignalInputs::ec] + ec_from_bus_ * vt;
        const ScalarT et   = initial[ScrxSignalInputs::et] + et_from_bus_ * vt;
        const ScalarT vuel = initial[ScrxSignalInputs::vuel];
        const ScalarT vs   = initial[ScrxSignalInputs::vs];
        const ScalarT voel = initial[ScrxSignalInputs::voel];

        const ScalarT msrc = (ONE<RealT> - Cswitch_) * et + Cswitch_;
        if (!std::isfinite(static_cast<RealT>(msrc)) || msrc == ZERO<RealT>)
        {
          Log::error() << "Scrx: initial source multiplier must be finite and nonzero\n";
          return 1;
        }

        const RealT efdp = static_cast<RealT>(h[EFD] / msrc);
        if (!(efdp >= Efdmin_ && efdp <= Efdmax_))
        {
          Log::error() << "Scrx: initial Efd' is outside limits\n";
          return 1;
        }

        const bool has_lag = Te_ > ZERO<RealT>;
        bypass_lag_        = static_cast<RealT>(!has_lag);

        const RealT   drive = has_lag ? efdp : iclamp(efdp);
        const ScalarT vll{drive / K_};
        const ScalarT ev   = vll;
        const ScalarT vref = ev + ec - vuel - vs - voel;
        if (!std::isfinite(static_cast<RealT>(vref)))
        {
          Log::error() << "Scrx: initial voltage reference must be finite\n";
          return 1;
        }

        y[XLL]  = ev;
        y[EFDP] = efdp;
        y[EV]   = ev;
        y[VLL]  = vll;
        y[MSRC] = msrc;

        vref_ = static_cast<RealT>(vref);
        if (auto port = ports_.in.template get<ScrxSignalInputs::vref>())
        {
          port.writeValue(vref_);
        }

        y_.setDataUpdated();
        yp_.setToZero();

        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
        return 0;
      }

      /**
       * @brief Invert Math::clamp over the field-voltage limits
       *
       * @param[in] output Limited exciter output.
       * @return Finite input for which Math::clamp gives @p output to roundoff.
       * @pre @p output is between `Efdmin` and `Efdmax`.
       */
      template <typename scalar_type, typename index_type>
      typename Scrx<scalar_type, index_type>::RealT
      Scrx<scalar_type, index_type>::iclamp(RealT output) const
      {
        const RealT mu  = Math::MU<RealT>;
        const RealT eps = std::numeric_limits<RealT>::epsilon();

        // expm1 preserves small margins in 1 - exp(-mu * margin).
        // At either limit the inverse is infinite. Floor the factors at epsilon
        // to keep the drive finite and reproduce the limit to roundoff.
        const RealT lower = std::max(-std::expm1(-mu * (output - Efdmin_)), eps);
        const RealT upper = std::max(-std::expm1(-mu * (Efdmax_ - output)), eps);
        return output + std::log(lower / upper) / mu;
      }

      /**
       * @brief Tag the differential variables
       *
       * A state with a zero time constant is algebraic.
       *
       * @return Zero on success.
       * @pre allocate() has completed.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);

        tag_[XLL]  = Tb_ > ZERO<RealT>;
        tag_[EFDP] = Te_ > ZERO<RealT>;
        return 0;
      }

      /**
       * @brief Set the absolute tolerance of every internal variable
       *
       * @param[in] rel_tol Solver relative tolerance.
       * @return Zero on success.
       * @pre allocate() has completed.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Map external variables and coupling terms to system indices
       *
       * @return Zero on success.
       * @pre allocate() has completed and the system has numbered its variables.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::setIndices()
      {
        auto* w_indices = w_indices_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);

        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          const auto  index = static_cast<size_t>(input);
          const auto& port  = ports_.in[input];

          w_indices[index] = port ? port.signalVariableIndex() : INVALID_INDEX<IdxT>;
        }

        w_indices_.setDataUpdated();

        return 0;
      }

      /**
       * @brief Evaluate the residual using the gathered bus voltage and signals
       *
       * @return Zero on success.
       * @pre initialize() has completed.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateResidual()
      {
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        const auto* w  = w_.getData();
        auto*       f  = f_.getData();
        auto*       h  = h_.getData();

        if (const int status = evaluateInternalResidual(y, yp, w, f); status != 0)
        {
          return status;
        }

        if (const int status = evaluateCouplingResidual(y, yp, w, h); status != 0)
        {
          return status;
        }

        f_.setDataUpdated();
        h_.setDataUpdated();

        return 0;
      }

      /**
       * @brief Evaluate the lead-lag, limited exciter and source multiplier
       *
       * Free of branches so that Enzyme differentiates a fixed structure.
       *
       * @param[in] y Internal variables in ScrxInternalVariables order.
       * @param[in] yp Internal derivatives in the same order.
       * @param[in] w Signal inputs in ScrxExternalVariables order.
       * @param[out] f Residuals in ScrxInternalVariables order.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Scrx<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xll  = y[XLL];
        const ScalarT efdp = y[EFDP];
        const ScalarT ev   = y[EV];
        const ScalarT vll  = y[VLL];
        const ScalarT msrc = y[MSRC];

        const ScalarT vr   = w[VR];
        const ScalarT vi   = w[VI];
        const ScalarT vt   = std::sqrt(vr * vr + vi * vi);
        const ScalarT ec   = w[EC] + ec_from_bus_ * vt;
        const ScalarT et   = w[ET] + et_from_bus_ * vt;
        const ScalarT vref = w[VREF];
        const ScalarT vuel = w[VUEL];
        const ScalarT vs   = w[VS];
        const ScalarT voel = w[VOEL];

        const ScalarT xll_dot  = yp[XLL];
        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT drive    = K_ * vll;

        f[XLL]  = -Tb_ * xll_dot - xll + ev;
        f[EFDP] = -Te_ * efdp_dot
                  + (ONE<RealT> - bypass_lag_) * Math::antiwindup(efdp, drive - efdp, Efdmin_, Efdmax_)
                  + bypass_lag_ * (Math::clamp(drive, Efdmin_, Efdmax_) - efdp);
        f[EV]   = -ev + vref + uel_on_ * vuel + vs + oel_on_ * voel - ec;
        f[VLL]  = Ta_ * xll_dot - vll + xll;
        f[MSRC] = -msrc + (ONE<RealT> - Cswitch_) * et + Cswitch_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Scrx<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[EFD] = y[MSRC] * y[EFDP];

        return 0;
      }

      /**
       * @brief Copy the bus voltage and signal inputs into w_
       *
       * @pre allocate() has completed.
       * @post An unconnected `vref` has the reference found by initialize(). Any
       *       other unconnected input is zero.
       */
      template <typename scalar_type, typename index_type>
      void Scrx<scalar_type, index_type>::gather()
      {
        auto* w = w_.getData();

        if (const auto& bus = bus_ports_.template get<ScrxBuses::bus>(); bus.connected())
        {
          w[VR] = bus->Vr();
          w[VI] = bus->Vi();
        }

        w[VREF] = vref_;
        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          if (const auto& port = ports_.in[input])
          {
            const auto index = static_cast<size_t>(input);
            w[index]         = port.readSignal();
          }
        }

        w_.setDataUpdated();
      }

      /**
       * @brief Read the parameters
       *
       * An omitted parameter keeps the default in the model README.
       *
       * @param[in] data Parameters and monitored variables.
       * @throws std::invalid_argument when a value is not numeric or finite, or
       *         a time constant is negative.
       */
      template <typename scalar_type, typename index_type>
      void Scrx<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Scrx");

        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K_       = reader.readReal(Params::K).value_or(K_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Efdmax_  = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_  = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Cswitch_ = reader.readReal(Params::Cswitch).value_or(Cswitch_);
        Rc_Rfd_  = reader.readReal(Params::Rc_Rfd).value_or(Rc_Rfd_);
      }

      /**
       * @brief Access the monitor
       *
       * @return Monitor of this model.
       */
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Scrx<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Bind SCRX monitor selections
       */
      template <typename scalar_type, typename index_type>
      void Scrx<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(
            Variable::efd,
            [this]
            {
              const auto* h = h_.getData();
              return h[EFD];
            });
        monitor_->set(
            Variable::efd_pre,
            [this]
            {
              const auto* y = y_.getData();
              return y[EFDP];
            });
        monitor_->set(
            Variable::vll,
            [this]
            {
              const auto* y = y_.getData();
              return y[VLL];
            });
        monitor_->set(
            Variable::msrc,
            [this]
            {
              const auto* y = y_.getData();
              return y[MSRC];
            });
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

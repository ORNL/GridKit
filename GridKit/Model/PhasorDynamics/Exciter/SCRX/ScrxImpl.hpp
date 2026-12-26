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
        : ComponentT(std::type_identity<Scrx>{}),
          monitor_(std::make_unique<MonitorT>(data))
      {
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
       * @post A connected `efd` node refers to the internal field voltage, which
       *       the machine sets before initialize().
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(InternalVariablesT::EFD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }

        const auto size = static_cast<size_t>(size_);
        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<ExternalVariablesT>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        if (auto port = ports_.out.template get<ScrxSignalOutputs::efd>())
        {
          port.link(&y_.getData()[EFD], &this->getVariableIndex(static_cast<IdxT>(EFD)));
        }

        allocated_ = true;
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
        const ScalarT* p = p_.getData();

        const RealT Ta     = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Ta)]);
        const RealT Tb     = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Tb)]);
        const RealT K      = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::K)]);
        const RealT Efdmax = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmax)]);
        const RealT Efdmin = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmin)]);

        Model::ConfigurationChecks checks("Scrx");

        checks.check(Tb > ZERO<RealT> || Ta == ZERO<RealT>, "Ta must be zero when Tb is zero");
        checks.check(K != ZERO<RealT>, "K must be nonzero");
        checks.check(Efdmin < Efdmax, "Efdmin must be less than Efdmax");
        checks.check(Cswitch_ == ZERO<RealT> || Cswitch_ == ONE<RealT>, "Cswitch must be 0 or 1");

        if (!ports_.in.template get<ScrxSignalInputs::ec>()
            || (Cswitch_ == ZERO<RealT> && !ports_.in.template get<ScrxSignalInputs::et>()))
        {
          bus_ports_.verify(checks);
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
        const ScalarT* p = p_.getData();

        const RealT Tb     = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Tb)]);
        const RealT K      = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::K)]);
        const RealT Te     = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Te)]);
        const RealT Efdmax = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmax)]);
        const RealT Efdmin = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmin)]);

        const auto XLL  = static_cast<size_t>(InternalVariablesT::XLL);
        const auto EFDP = static_cast<size_t>(InternalVariablesT::EFDP);
        const auto EV   = static_cast<size_t>(InternalVariablesT::EV);
        const auto VLL  = static_cast<size_t>(InternalVariablesT::VLL);
        const auto MSRC = static_cast<size_t>(InternalVariablesT::MSRC);
        const auto EFD  = static_cast<size_t>(InternalVariablesT::EFD);

        if (!this->verifyAndLog())
        {
          return 1;
        }

        ec_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::ec>());
        et_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::et>());

        // Separate limiter coefficients keep the summing junction sparse-solvable in Enzyme.
        uel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::vuel>().connected());
        oel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::voel>().connected());
        readInputs();

        auto*         y    = y_.getData();
        const auto*   wb   = wb_.getData();
        const auto*   ws   = ws_.getData();
        const ScalarT vt   = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT ec   = ws[static_cast<size_t>(ExternalVariablesT::EC)] + ec_from_bus_ * vt;
        const ScalarT et   = ws[static_cast<size_t>(ExternalVariablesT::ET)] + et_from_bus_ * vt;
        const ScalarT vuel = ws[static_cast<size_t>(ExternalVariablesT::VUEL)];
        const ScalarT vs   = ws[static_cast<size_t>(ExternalVariablesT::VS)];
        const ScalarT voel = ws[static_cast<size_t>(ExternalVariablesT::VOEL)];

        const ScalarT msrc = (ONE<RealT> - Cswitch_) * et + Cswitch_;
        if (!std::isfinite(static_cast<RealT>(msrc)) || msrc == ZERO<RealT>)
        {
          Log::error() << "Scrx: initial source multiplier must be finite and nonzero\n";
          return 1;
        }

        const RealT efdp = static_cast<RealT>(y[EFD] / msrc);
        if (!(efdp >= Efdmin && efdp <= Efdmax))
        {
          Log::error() << "Scrx: initial Efd' is outside limits\n";
          return 1;
        }

        const bool has_lag = Te > ZERO<RealT>;
        bypass_lag_        = static_cast<RealT>(!has_lag);
        bypass_lead_lag_   = static_cast<RealT>(Tb == ZERO<RealT>);

        const RealT   drive = has_lag ? efdp : iclamp(efdp);
        const ScalarT vll{drive / K};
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
        const ScalarT* p = p_.getData();

        const RealT Efdmax = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmax)]);
        const RealT Efdmin = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Efdmin)]);

        const RealT mu  = Math::MU<RealT>;
        const RealT eps = std::numeric_limits<RealT>::epsilon();

        // expm1 preserves small margins in 1 - exp(-mu * margin).
        // At either limit the inverse is infinite. Floor the factors at epsilon
        // to keep the drive finite and reproduce the limit to roundoff.
        const RealT lower = std::max(-std::expm1(-mu * (output - Efdmin)), eps);
        const RealT upper = std::max(-std::expm1(-mu * (Efdmax - output)), eps);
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
        const ScalarT* p = p_.getData();

        const RealT Tb = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Tb)]);
        const RealT Te = static_cast<RealT>(p[static_cast<size_t>(ScrxParameters::Te)]);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[static_cast<size_t>(InternalVariablesT::XLL)]  = Tb > ZERO<RealT>;
        tag_[static_cast<size_t>(InternalVariablesT::EFDP)] = Te > ZERO<RealT>;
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
       * @brief Set the system variable indices of the connected signal inputs
       *
       * @return Zero on success.
       * @pre allocate() has completed and the system has numbered its variables.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::setSignalIndices()
      {
        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          const auto& port                        = ports_.in[input];
          ws_indices_[static_cast<size_t>(input)] = port ? port.signalVariableIndex() : INVALID_INDEX<IdxT>;
        }
        return 0;
      }

      /**
       * @brief Evaluate the residual at the current bus voltage and signals
       *
       * @return Zero on success.
       * @pre initialize() has completed.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::evaluateResidual()
      {
        readInputs();
        evaluateInternalResidual(y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), p_.getData(), f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Evaluate the lead-lag, limited exciter and source multiplier
       *
       * Free of branches so that Enzyme differentiates a fixed structure.
       *
       * @param[in] y Internal variables in ScrxInternalVariables order.
       * @param[in] yp Internal derivatives in the same order.
       * @param[in] wb Real and imaginary terminal voltage.
       * @param[in] ws Signal inputs in ScrxExternalVariables order.
       * @param[out] f Residuals in ScrxInternalVariables order.
       * @return Zero on success.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Scrx<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          const ScalarT* p,
          ScalarT*       f) const
      {
        const ScalarT Ta     = p[static_cast<size_t>(ScrxParameters::Ta)];
        const ScalarT Tb     = p[static_cast<size_t>(ScrxParameters::Tb)];
        const ScalarT K      = p[static_cast<size_t>(ScrxParameters::K)];
        const ScalarT Te     = p[static_cast<size_t>(ScrxParameters::Te)];
        const ScalarT Efdmax = p[static_cast<size_t>(ScrxParameters::Efdmax)];
        const ScalarT Efdmin = p[static_cast<size_t>(ScrxParameters::Efdmin)];

        const auto XLL  = static_cast<size_t>(InternalVariablesT::XLL);
        const auto EFDP = static_cast<size_t>(InternalVariablesT::EFDP);
        const auto EV   = static_cast<size_t>(InternalVariablesT::EV);
        const auto VLL  = static_cast<size_t>(InternalVariablesT::VLL);
        const auto MSRC = static_cast<size_t>(InternalVariablesT::MSRC);
        const auto EFD  = static_cast<size_t>(InternalVariablesT::EFD);

        const ScalarT xll  = y[XLL];
        const ScalarT efdp = y[EFDP];
        const ScalarT ev   = y[EV];
        const ScalarT vll  = y[VLL];
        const ScalarT msrc = y[MSRC];
        const ScalarT efd  = y[EFD];

        const ScalarT vt   = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT ec   = ws[static_cast<size_t>(ExternalVariablesT::EC)] + ec_from_bus_ * vt;
        const ScalarT et   = ws[static_cast<size_t>(ExternalVariablesT::ET)] + et_from_bus_ * vt;
        const ScalarT vref = ws[static_cast<size_t>(ExternalVariablesT::VREF)];
        const ScalarT vuel = ws[static_cast<size_t>(ExternalVariablesT::VUEL)];
        const ScalarT vs   = ws[static_cast<size_t>(ExternalVariablesT::VS)];
        const ScalarT voel = ws[static_cast<size_t>(ExternalVariablesT::VOEL)];

        const ScalarT xll_dot  = yp[XLL];
        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT drive    = K * vll;

        f[XLL]  = -Tb * xll_dot - xll + ev;
        f[EFDP] = -Te * efdp_dot
                  + (ONE<RealT> - bypass_lag_) * Math::antiwindup(efdp, drive - efdp, Efdmin, Efdmax)
                  + bypass_lag_ * (Math::clamp(drive, Efdmin, Efdmax) - efdp);
        f[EV]   = -ev + vref + uel_on_ * vuel + vs + oel_on_ * voel - ec;
        f[VLL]  = -vll + Math::leadlag(ev, xll, Ta, Tb + bypass_lead_lag_);
        f[MSRC] = -msrc + (ONE<RealT> - Cswitch_) * et + Cswitch_;
        f[EFD]  = -efd + msrc * efdp;

        return 0;
      }

      /**
       * @brief Copy the bus voltage and signal inputs into the local buffers
       *
       * @pre allocate() has completed.
       * @post An unconnected `vref` has the reference found by initialize(). Any
       *       other unconnected input is zero.
       */
      template <typename scalar_type, typename index_type>
      void Scrx<scalar_type, index_type>::readInputs()
      {
        if (const auto& bus = bus_ports_.template get<ScrxBuses::bus>(); bus.connected())
        {
          auto* wb = wb_.getData();
          wb[0]    = bus->Vr();
          wb[1]    = bus->Vi();
        }

        const auto VREF = static_cast<size_t>(ExternalVariablesT::VREF);
        auto*      ws   = ws_.getData();
        ws[VREF]        = vref_;
        for (auto input : Utilities::enum_values<ScrxSignalInputs>())
        {
          if (const auto& port = ports_.in[input])
          {
            ws[static_cast<size_t>(input)] = port.readSignal();
          }
        }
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

        ScalarT* p = p_.getData();

        p[static_cast<size_t>(Params::Ta)]     = reader.readNonNegative(Params::Ta).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Tb)]     = reader.readNonNegative(Params::Tb).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::K)]      = reader.readReal(Params::K).value_or(ONE<RealT>);
        p[static_cast<size_t>(Params::Te)]     = reader.readNonNegative(Params::Te).value_or(ZERO<RealT>);
        p[static_cast<size_t>(Params::Efdmax)] = reader.readReal(Params::Efdmax).value_or(5.0);
        p[static_cast<size_t>(Params::Efdmin)] = reader.readReal(Params::Efdmin).value_or(-5.0);
        Cswitch_                               = reader.readReal(Params::Cswitch).value_or(Cswitch_);
        p[static_cast<size_t>(Params::Rc_Rfd)] = reader.readReal(Params::Rc_Rfd).value_or(ZERO<RealT>);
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
       * @brief Bind each monitored variable to its internal variable
       */
      template <typename scalar_type, typename index_type>
      void Scrx<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(InternalVariablesT::EFD)]; });
        monitor_->set(Variable::efd_pre, [this]
                      { return y_.getData()[static_cast<size_t>(InternalVariablesT::EFDP)]; });
        monitor_->set(Variable::vll, [this]
                      { return y_.getData()[static_cast<size_t>(InternalVariablesT::VLL)]; });
        monitor_->set(Variable::msrc, [this]
                      { return y_.getData()[static_cast<size_t>(InternalVariablesT::MSRC)]; });
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit

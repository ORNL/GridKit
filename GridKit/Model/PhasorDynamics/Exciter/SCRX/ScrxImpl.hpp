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
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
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
       * @post A connected `efd` node refers to the internal field voltage.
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
        Model::ConfigurationChecks checks("Scrx");

        checks.check(Tb_ > ZERO<RealT> || Ta_ == ZERO<RealT>, "Ta must be zero when Tb is zero");
        checks.check(K_ != ZERO<RealT>, "K must be nonzero");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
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
       * @brief Initialize SCRX at the supplied operating point.
       *
       * @return Zero on success, nonzero for invalid configuration or initial values.
       * @pre allocate() has completed.
       */
      template <typename scalar_type, typename index_type>
      int Scrx<scalar_type, index_type>::initialize()
      {
        const auto XLL  = static_cast<size_t>(InternalVariablesT::XLL);
        const auto EFDP = static_cast<size_t>(InternalVariablesT::EFDP);
        const auto EV   = static_cast<size_t>(InternalVariablesT::EV);
        const auto VLL  = static_cast<size_t>(InternalVariablesT::VLL);
        const auto MSRC = static_cast<size_t>(InternalVariablesT::MSRC);
        const auto EFD  = static_cast<size_t>(InternalVariablesT::EFD);

        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }

        ec_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::ec>());
        et_from_bus_ = static_cast<RealT>(!ports_.in.template get<ScrxSignalInputs::et>());

        // Separate limiter coefficients keep the summing junction sparse-solvable in Enzyme.
        uel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::vuel>().connected() || vuel_ != ZERO<RealT>);
        oel_on_ = static_cast<RealT>(ports_.in.template get<ScrxSignalInputs::voel>().connected() || voel_ != ZERO<RealT>);
        ScalarT wb[2]{};
        if (const auto& bus = bus_ports_.template get<ScrxBuses::bus>(); bus.connected())
        {
          wb[0] = bus->Vr();
          wb[1] = bus->Vi();
        }
        const RealT   vt   = static_cast<RealT>(std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]));
        const RealT   ec   = (ONE<RealT> - ec_from_bus_) * ec_;
        const RealT   et   = (ONE<RealT> - et_from_bus_) * et_;
        const ScalarT ws[] = {ScalarT{ec}, ScalarT{et}, ScalarT{vref_}, ScalarT{vuel_}, ScalarT{vs_}, ScalarT{voel_}};

        const RealT msrc = (ONE<RealT> - Cswitch_) * (et + et_from_bus_ * vt) + Cswitch_;
        if (!std::isfinite(msrc) || msrc == ZERO<RealT>)
        {
          Log::error() << "Scrx: initial source multiplier must be finite and nonzero\n";
          return 1;
        }

        const RealT efdp = efd_ / msrc;
        if (!(efdp >= Efdmin_ && efdp <= Efdmax_))
        {
          Log::error() << "Scrx: initial Efd' is outside limits\n";
          return 1;
        }

        bypass_lag_    = static_cast<RealT>(Te_ == ZERO<RealT>);
        const RealT ev = vref_ + uel_on_ * vuel_ + vs_ + oel_on_ * voel_ - ec - ec_from_bus_ * vt;
        ScalarT     y[Utilities::enum_size<InternalVariablesT>()]{};
        y[XLL]  = ev;
        y[EFDP] = efdp;
        y[EV]   = ev;
        y[VLL]  = ev;
        y[MSRC] = msrc;
        y[EFD]  = efd_;

        ScalarT yp[std::size(y)]{};
        ScalarT f[std::size(y)]{};
        evaluateInternalResidual(y, yp, wb, ws, f);
        if (!this->verifyInitialResidual(f))
        {
          return 1;
        }

        std::copy_n(y, std::size(y), y_.getData());
        y_.setDataUpdated();
        yp_.setToZero();
        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
        return 0;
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
        tag_[static_cast<size_t>(InternalVariablesT::XLL)]  = Tb_ > ZERO<RealT>;
        tag_[static_cast<size_t>(InternalVariablesT::EFDP)] = Te_ > ZERO<RealT>;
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
          ws_indices_[static_cast<size_t>(input)] = INVALID_INDEX<IdxT>;
          if (port)
          {
            ws_indices_[static_cast<size_t>(input)] = port.signalVariableIndex();
          }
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
        evaluateInternalResidual(y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), f_.getData());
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
          ScalarT*       f)
      {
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
        const ScalarT drive    = K_ * vll;

        f[XLL]  = -Tb_ * xll_dot - xll + ev;
        f[EFDP] = -Te_ * efdp_dot
                  + (ONE<RealT> - bypass_lag_) * Math::antiwindup(efdp, drive - efdp, Efdmin_, Efdmax_)
                  + bypass_lag_ * (Math::clamp(drive, Efdmin_, Efdmax_) - efdp);
        f[EV]   = -ev + vref + uel_on_ * vuel + vs + oel_on_ * voel - ec;
        f[VLL]  = Ta_ * xll_dot - vll + xll;
        f[MSRC] = -msrc + (ONE<RealT> - Cswitch_) * et + Cswitch_;
        f[EFD]  = -efd + msrc * efdp;

        return 0;
      }

      /**
       * @brief Copy the bus voltage and signal inputs into the local buffers
       *
       * @pre allocate() has completed.
       * @post Unconnected control inputs retain their supplied values.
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

        auto* ws                                          = ws_.getData();
        ws[static_cast<size_t>(ExternalVariablesT::VREF)] = vref_;
        ws[static_cast<size_t>(ExternalVariablesT::VS)]   = vs_;
        ws[static_cast<size_t>(ExternalVariablesT::VUEL)] = vuel_;
        ws[static_cast<size_t>(ExternalVariablesT::VOEL)] = voel_;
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

        Ta_      = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K_       = reader.readReal(Params::K).value_or(K_);
        Te_      = reader.readNonNegative(Params::Te).value_or(Te_);
        Efdmax_  = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Efdmin_  = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Cswitch_ = reader.readReal(Params::Cswitch).value_or(Cswitch_);
        Rc_Rfd_  = reader.readReal(Params::Rc_Rfd).value_or(Rc_Rfd_);

        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Scrx");
        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ec_   = initial_values.readReal(InitialValue::ec).value_or(ec_);
        et_   = initial_values.readReal(InitialValue::et).value_or(et_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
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

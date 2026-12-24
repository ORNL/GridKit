/**
 * @file Svsmo3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO3 converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO3/Svsmo3.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO3/Svsmo3Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a SVSMO3 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo3<scalar_type, index_type>::Svsmo3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo3InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Svsmo3<scalar_type, index_type>::~Svsmo3()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(Svsmo3InternalVariables::IR);
        const auto II  = static_cast<size_t>(Svsmo3InternalVariables::II);
        const auto QBR = static_cast<size_t>(Svsmo3InternalVariables::QBR);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<Svsmo3ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<Svsmo3SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the SVSMO3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo3");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "modbase must be positive");
        checks.check(dbd_ == ZERO<RealT>, "dbd must be zero; the voltage deadband is not modeled");
        checks.check(Ishrt_ == ONE<RealT>, "Ishrt must be 1; the short-term rating is not modeled");
        checks.check(!ecap_, "ecap must be 0; mechanically switched shunts are not modeled");
        checks.check(sdelay_ == ZERO<RealT>, "sdelay must be zero; the delay is not modeled");
        checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
        checks.check(Imax1_ > ZERO<RealT>, "Imax1 must be positive");
        checks.check(Idbd_ > ZERO<RealT>, "Idbd must be positive");
        checks.check(vemin_ < ZERO<RealT> && vemax_ > ZERO<RealT>, "vemin must be negative and vemax positive");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(ZERO<RealT> <= UV2_ && UV2_ < UV1_ && UV1_ < OV1_ && OV1_ < OV2_, "UV2, UV1, OV1 and OV2 must be nonnegative and increasing");
        checks.check(V2_ < V1_, "V2 must be less than V1");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");

        auto check_attached_signal = [&]<Svsmo3SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Svsmo3SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Svsmo3SignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(Svsmo3InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Svsmo3InternalVariables::X2);
        const auto IT    = static_cast<size_t>(Svsmo3InternalVariables::IT);
        const auto X4    = static_cast<size_t>(Svsmo3InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Svsmo3InternalVariables::X5);
        const auto VM    = static_cast<size_t>(Svsmo3InternalVariables::VM);
        const auto VCOMP = static_cast<size_t>(Svsmo3InternalVariables::VCOMP);
        const auto VREFC = static_cast<size_t>(Svsmo3InternalVariables::VREFC);
        const auto ILIM  = static_cast<size_t>(Svsmo3InternalVariables::ILIM);
        const auto IORD  = static_cast<size_t>(Svsmo3InternalVariables::IORD);
        const auto IR    = static_cast<size_t>(Svsmo3InternalVariables::IR);
        const auto II    = static_cast<size_t>(Svsmo3InternalVariables::II);
        const auto QBR   = static_cast<size_t>(Svsmo3InternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Svsmo3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT qbr{qbranch_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT ilim  = Imax1_ * (Math::linseg(ec, UV2_, UV1_, ONE<RealT>) - Math::linseg(ec, OV1_, OV2_, ONE<RealT>));
        const ScalarT it    = this->toComponentBase(qbr / ec);
        const ScalarT vcomp = ec + it * (Xc0_ + nl_on_ * (Xc1_ - Xc0_ + (Xc2_ - Xc1_) * Math::below(ec, V1_) + (Xc3_ - Xc2_) * Math::below(ec, V2_)));
        const ScalarT ierr  = -Math::deadband2(it, -Idbd_, Idbd_);
        const ScalarT vrefc = vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kpr_ * ierr, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        const ScalarT verr  = Math::clamp(vrefc + vs - vcomp, vemin_, vemax_);

        y[X1]    = ec;
        y[X2]    = it;
        y[IT]    = it;
        y[X4]    = ZERO<RealT>;
        y[X5]    = verr;
        y[VM]    = ec;
        y[VCOMP] = vcomp;
        y[VREFC] = vrefc;
        y[ILIM]  = ilim;
        y[IORD]  = clampMoving(Kp_ * verr + it, -ilim, ilim);
        y[IR]    = ir_;
        y[II]    = ii_;
        y[QBR]   = qbranch_;

        ports_.in.template get<Svsmo3SignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Svsmo3SignalInputs::vs>().writeValue(ScalarT{vs_});

        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(Svsmo3InternalVariables::X1);
        const auto X2 = static_cast<size_t>(Svsmo3InternalVariables::X2);
        const auto IT = static_cast<size_t>(Svsmo3InternalVariables::IT);
        const auto X4 = static_cast<size_t>(Svsmo3InternalVariables::X4);
        const auto X5 = static_cast<size_t>(Svsmo3InternalVariables::X5);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[IT] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(Svsmo3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo3ExternalVariables::VS);

        ws_indices_[VREF] = ports_.in.template get<Svsmo3SignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Svsmo3SignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo3<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(Svsmo3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo3ExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<Svsmo3SignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Svsmo3SignalInputs::vs>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svsmo3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1    = static_cast<size_t>(Svsmo3InternalVariables::X1);
        const auto X2    = static_cast<size_t>(Svsmo3InternalVariables::X2);
        const auto IT    = static_cast<size_t>(Svsmo3InternalVariables::IT);
        const auto X4    = static_cast<size_t>(Svsmo3InternalVariables::X4);
        const auto X5    = static_cast<size_t>(Svsmo3InternalVariables::X5);
        const auto VM    = static_cast<size_t>(Svsmo3InternalVariables::VM);
        const auto VCOMP = static_cast<size_t>(Svsmo3InternalVariables::VCOMP);
        const auto VREFC = static_cast<size_t>(Svsmo3InternalVariables::VREFC);
        const auto ILIM  = static_cast<size_t>(Svsmo3InternalVariables::ILIM);
        const auto IORD  = static_cast<size_t>(Svsmo3InternalVariables::IORD);
        const auto IR    = static_cast<size_t>(Svsmo3InternalVariables::IR);
        const auto II    = static_cast<size_t>(Svsmo3InternalVariables::II);
        const auto QBR   = static_cast<size_t>(Svsmo3InternalVariables::QBR);

        const auto VREF = static_cast<size_t>(Svsmo3ExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Svsmo3ExternalVariables::VS);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT it    = y[IT];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT vm    = y[VM];
        const ScalarT vcomp = y[VCOMP];
        const ScalarT vrefc = y[VREFC];
        const ScalarT ilim  = y[ILIM];
        const ScalarT iord  = y[IORD];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT it_dot = yp[IT];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT ierr     = -Math::deadband2(it, -Idbd_, Idbd_);
        const ScalarT verr     = Math::clamp(vrefc + vs - vcomp, vemin_, vemax_);
        const ScalarT y5       = Math::leadlag(verr, x5, Tc2_, Tb2_);
        const ScalarT rate_max = (ilim - x2) / TIME_CONSTANT_MINIMUM;
        const ScalarT rate_min = (-ilim - x2) / TIME_CONSTANT_MINIMUM;

        f[X1]    = -x1_dot + (ec - x1) / Tb1_;
        f[X2]    = -x2_dot + Math::min(Math::max(Ki_ * y5, rate_min), rate_max);
        f[IT]    = -it_dot + (iord - it) / To_;
        f[X4]    = -x4_dot + slow_on_ * Math::antiwindup(x4, Kir_ * ierr, Vrmin_, Vrmax_);
        f[X5]    = -x5_dot + (verr - x5) / Tb2_;
        f[VM]    = -vm + Math::leadlag(ec, x1, Tc1_, Tb1_);
        f[VCOMP] = -vcomp + vm + it * (Xc0_ + nl_on_ * (Xc1_ - Xc0_ + (Xc2_ - Xc1_) * Math::below(vm, V1_) + (Xc3_ - Xc2_) * Math::below(vm, V2_)));
        f[VREFC] = -vrefc + vref + slow_on_ * (Math::clamp(vref + Math::clamp(Kpr_ * ierr + x4, Vrmin_, Vrmax_), Vrefmin_, Vrefmax_) - vref);
        f[ILIM]  = -ilim + Imax1_ * (Math::linseg(vm, UV2_, UV1_, ONE<RealT>) - Math::linseg(vm, OV1_, OV2_, ONE<RealT>));
        f[IORD]  = -iord + clampMoving(Kp_ * y5 + x2, -ilim, ilim);
        f[IR]    = -this->toComponentBase(ec * ir) + vi * it;
        f[II]    = -this->toComponentBase(ec * ii) - vr * it;
        f[QBR]   = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo3<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(Svsmo3InternalVariables::IR);
        const auto II = static_cast<size_t>(Svsmo3InternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo3<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo3");
        const Model::ParameterReader    reader(data, "Svsmo3");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        modbase_ = reader.readReal(Params::modbase).value_or(modbase_);
        Xc0_     = reader.readNonNegative(Params::Xc0).value_or(Xc0_);
        Tc1_     = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_     = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readReal(Params::Ki).value_or(Ki_);
        vemax_   = reader.readReal(Params::vemax).value_or(vemax_);
        vemin_   = reader.readReal(Params::vemin).value_or(vemin_);
        To_      = reader.readNonNegative(Params::To).value_or(To_);
        Imax1_   = reader.readReal(Params::Imax1).value_or(Imax1_);
        dbd_     = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Kpr_     = reader.readNonNegative(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Idbd_    = reader.readReal(Params::Idbd).value_or(Idbd_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ishrt_   = reader.readReal(Params::Ishrt).value_or(Ishrt_);
        UV1_     = reader.readReal(Params::UV1).value_or(UV1_);
        UV2_     = reader.readReal(Params::UV2).value_or(UV2_);
        OV1_     = reader.readReal(Params::OV1).value_or(OV1_);
        OV2_     = reader.readReal(Params::OV2).value_or(OV2_);
        ecap_    = reader.readBool(Params::ecap).value_or(ecap_);
        sdelay_  = reader.readNonNegative(Params::sdelay).value_or(sdelay_);
        Flag1_   = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_   = reader.readBool(Params::Flag2).value_or(Flag2_);
        Xc1_     = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_     = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_     = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        V1_      = reader.readReal(Params::V1).value_or(V1_);
        V2_      = reader.readReal(Params::V2).value_or(V2_);
        Tc2_     = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_     = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Vrefmin_ = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_ = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::QBR)]; });
        monitor_->set(Variable::it, [this]
                      { return y_.getData()[static_cast<size_t>(Svsmo3InternalVariables::IT)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Svsmo3: Tb1, To, and Tb2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo3<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tb1_ < TIME_CONSTANT_MINIMUM || To_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        To_  = std::max(To_, TIME_CONSTANT_MINIMUM);
        Tb2_ = std::max(Tb2_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(modbase_ * static_cast<RealT>(1.0e6));

        nl_on_   = static_cast<RealT>(Flag2_);
        slow_on_ = static_cast<RealT>(Flag1_);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo3<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo3<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo3<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svsmo3<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit

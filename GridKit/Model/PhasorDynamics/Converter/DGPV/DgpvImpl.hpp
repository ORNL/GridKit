/**
 * @file DgpvImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DGPV converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <numeric>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DGPV/Dgpv.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/DGPV/DgpvData.hpp>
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
       * @brief Construct a DGPV converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dgpv<scalar_type, index_type>::Dgpv(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<DgpvInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Dgpv<scalar_type, index_type>::~Dgpv()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(DgpvInternalVariables::IR);
        const auto II  = static_cast<size_t>(DgpvInternalVariables::II);
        const auto PBR = static_cast<size_t>(DgpvInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(DgpvInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<DgpvExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<DgpvSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<DgpvSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<DgpvSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<DgpvSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the DGPV configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dgpv<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dgpv");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vt0_ < Vt1_ && Vt1_ < Vt2_ && Vt2_ < Vt3_, "Vt0 to Vt3 must be increasing");
        checks.check(Vrflag_ == ONE<RealT>, "Vrflag must be 1; partial and permanent voltage cut-out are not modeled");
        checks.check(Ft0_ < Ft1_ && Ft1_ < Ft2_ && Ft2_ < Ft3_, "Ft0 to Ft3 must be increasing");
        checks.check(Frflag_ == ONE<RealT>, "Frflag must be 1; partial and permanent frequency cut-out are not modeled");

        auto check_attached_signal = [&]<DgpvSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<DgpvSignalInputs::freq>("freq");
        check_attached_signal.template operator()<DgpvSignalInputs::pref>("pref");
        check_attached_signal.template operator()<DgpvSignalInputs::qref>("qref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal current
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::initialize()
      {
        const auto CUT = static_cast<size_t>(DgpvInternalVariables::CUT);
        const auto IR  = static_cast<size_t>(DgpvInternalVariables::IR);
        const auto II  = static_cast<size_t>(DgpvInternalVariables::II);
        const auto PBR = static_cast<size_t>(DgpvInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(DgpvInternalVariables::QBR);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Dgpv: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr = static_cast<RealT>(Vr());
        const RealT vi = static_cast<RealT>(Vi());
        const RealT ec = std::sqrt(vr * vr + vi * vi);
        const RealT ir = ir_;
        const RealT ii = ii_;

        if (auto port = ports_.in.template get<DgpvSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT freq = static_cast<RealT>(freq_set_);

        ret = std::isfinite(vr) && std::isfinite(vi) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(freq);
        if (!ret)
        {
          Log::error() << "Dgpv: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Dgpv: initial bus voltage must be nonzero\n";
          return 1;
        }

        W0_             = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const RealT pbr = vr * ir + vi * ii;
        const RealT qbr = vi * ir - vr * ii;
        const RealT fv  = Math::linseg(ec, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vt2_, Vt3_, ONE<RealT>));
        const RealT ff  = Math::linseg(W0_ * freq, W0_ * Ft0_, W0_ * Ft1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(W0_ * freq, W0_ * Ft2_, W0_ * Ft3_, ONE<RealT>));
        const RealT cut = fv * ff;

        ret = cut > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Dgpv: all generation is cut out at the initial voltage and frequency\n";
          return 1;
        }

        RealT iur = this->toComponentBase(ir) / cut;
        RealT iui = this->toComponentBase(ii) / cut;
        if (Imax_ > ZERO<RealT>)
        {
          const RealT limit  = Imax_ * Imax_;
          const RealT square = iur * iur + iui * iui;
          ret                = square < limit;
          if (!ret)
          {
            Log::error() << "Dgpv: initial terminal current exceeds Imax\n";
            return 1;
          }
          if (square > ZERO<RealT>)
          {
            // Square of the unlimited current whose limited value is the terminal current
            const RealT upper   = limit + Math::ramp(ZERO<RealT>) * square / (limit - square);
            const RealT source  = bisect(square, upper, [limit, square](RealT value)
                                        { return value * limit - square * (limit + Math::ramp(value - limit)); });
            iur                *= std::sqrt(source / square);
            iui                *= std::sqrt(source / square);
          }
        }
        const RealT vdiv = Math::max(ec, Vtmin_);

        y[CUT] = cut;
        y[IR]  = ir;
        y[II]  = ii;
        y[PBR] = pbr;
        y[QBR] = qbr;

        pref_set_ = this->toSystemBase(vdiv * (vr * iur + vi * iui) / ec);
        if (auto port = ports_.in.template get<DgpvSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        qref_set_ = this->toSystemBase(vdiv * (vi * iur - vr * iui) / ec);
        if (auto port = ports_.in.template get<DgpvSignalInputs::qref>())
        {
          port.writeValue(qref_set_);
        }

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
      int Dgpv<scalar_type, index_type>::tagDifferentiable()
      {
        const auto CUT = static_cast<size_t>(DgpvInternalVariables::CUT);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[CUT] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::setSignalIndices()
      {
        const auto FREQ = static_cast<size_t>(DgpvExternalVariables::FREQ);
        const auto PREF = static_cast<size_t>(DgpvExternalVariables::PREF);
        const auto QREF = static_cast<size_t>(DgpvExternalVariables::QREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<DgpvSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<DgpvSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<DgpvSignalInputs::qref>())
        {
          ws_indices_[QREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Dgpv<scalar_type, index_type>::evaluateResidual()
      {
        const auto FREQ = static_cast<size_t>(DgpvExternalVariables::FREQ);
        const auto PREF = static_cast<size_t>(DgpvExternalVariables::PREF);
        const auto QREF = static_cast<size_t>(DgpvExternalVariables::QREF);

        auto* ws = ws_.getData();

        ws[FREQ] = freq_set_;
        ws[PREF] = pref_set_;
        ws[QREF] = qref_set_;

        if (auto port = ports_.in.template get<DgpvSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<DgpvSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<DgpvSignalInputs::qref>())
        {
          ws[QREF] = port.readSignal();
        }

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
      const Model::VariableMonitorBase* Dgpv<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Dgpv<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto CUT = static_cast<size_t>(DgpvInternalVariables::CUT);
        const auto IR  = static_cast<size_t>(DgpvInternalVariables::IR);
        const auto II  = static_cast<size_t>(DgpvInternalVariables::II);
        const auto PBR = static_cast<size_t>(DgpvInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(DgpvInternalVariables::QBR);

        const auto FREQ = static_cast<size_t>(DgpvExternalVariables::FREQ);
        const auto PREF = static_cast<size_t>(DgpvExternalVariables::PREF);
        const auto QREF = static_cast<size_t>(DgpvExternalVariables::QREF);

        const ScalarT cut = y[CUT];
        const ScalarT ir  = y[IR];
        const ScalarT ii  = y[II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT cut_dot = yp[CUT];

        const ScalarT freq = ws[FREQ];
        const ScalarT pref = this->toComponentBase(ws[PREF]);
        const ScalarT qref = this->toComponentBase(ws[QREF]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vdiv  = Math::max(ec, Vtmin_);
        const ScalarT fv    = Math::linseg(ec, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vt2_, Vt3_, ONE<RealT>));
        const ScalarT ff    = Math::linseg(W0_ * freq, W0_ * Ft0_, W0_ * Ft1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(W0_ * freq, W0_ * Ft2_, W0_ * Ft3_, ONE<RealT>));
        const ScalarT ipc   = pref / vdiv;
        const ScalarT iqc   = qref / vdiv;
        const ScalarT scale = Imax_ / std::sqrt(Imax_ * Imax_ + Math::ramp(ipc * ipc + iqc * iqc - Imax_ * Imax_));
        const ScalarT ip    = cut * scale * ipc;
        const ScalarT iq    = cut * scale * iqc;

        f[CUT] = -cut_dot + (fv * ff - cut) / Tcut_;
        f[IR]  = -this->toComponentBase(ec * ir) + vr * ip + vi * iq;
        f[II]  = -this->toComponentBase(ec * ii) + vi * ip - vr * iq;
        f[PBR] = -pbr + vr * ir + vi * ii;
        f[QBR] = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Dgpv<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(DgpvInternalVariables::IR);
        const auto II = static_cast<size_t>(DgpvInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Bisect a bracketed nondecreasing residual to machine rounding
       *
       * Used only by initialize().
       *
       * @param[in] a Lower endpoint.
       * @param[in] b Upper endpoint.
       * @param[in] residual Residual callable.
       * @return The endpoint with the smaller residual magnitude.
       */
      template <typename scalar_type, typename index_type>
      template <typename FuncT>
      typename Dgpv<scalar_type, index_type>::RealT Dgpv<scalar_type, index_type>::bisect(RealT a, RealT b, FuncT residual)
      {
        while (true)
        {
          const RealT mid = std::midpoint(a, b);
          if (mid <= a || b <= mid)
          {
            break;
          }
          if (residual(mid) <= ZERO<RealT>)
          {
            a = mid;
          }
          else
          {
            b = mid;
          }
        }
        if (std::abs(residual(a)) <= std::abs(residual(b)))
        {
          return a;
        }
        return b;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Dgpv<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dgpv");
        const Model::ParameterReader    reader(data, "Dgpv");

        ir_     = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_     = initial_values.readReal(InitialValue::ii).value_or(ii_);
        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Imax_   = reader.readReal(Params::Imax).value_or(Imax_);
        Vt0_    = reader.readReal(Params::Vt0).value_or(Vt0_);
        Vt1_    = reader.readReal(Params::Vt1).value_or(Vt1_);
        Vt2_    = reader.readReal(Params::Vt2).value_or(Vt2_);
        Vt3_    = reader.readReal(Params::Vt3).value_or(Vt3_);
        Vrflag_ = reader.readReal(Params::Vrflag).value_or(Vrflag_);
        Ft0_    = reader.readReal(Params::Ft0).value_or(Ft0_);
        Ft1_    = reader.readReal(Params::Ft1).value_or(Ft1_);
        Ft2_    = reader.readReal(Params::Ft2).value_or(Ft2_);
        Ft3_    = reader.readReal(Params::Ft3).value_or(Ft3_);
        Frflag_ = reader.readReal(Params::Frflag).value_or(Frflag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dgpv<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(DgpvInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(DgpvInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(DgpvInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(DgpvInternalVariables::QBR)]; });
        monitor_->set(Variable::cut, [this]
                      { return y_.getData()[static_cast<size_t>(DgpvInternalVariables::CUT)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dgpv<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        Vtmin_ = static_cast<RealT>(0.01);
        Tcut_  = static_cast<RealT>(1.0e-3);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dgpv<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dgpv<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dgpv<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dgpv<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
